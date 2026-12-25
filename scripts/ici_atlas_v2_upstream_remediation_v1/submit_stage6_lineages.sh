#!/usr/bin/env bash
# SLURM orchestrator for Stage 6 Full-Lineage Fine Annotation on top of Option A remediated atlas.
# Runs all 5 lineages (endothelial, stromal, b_plasma, myeloid, t_nk) through the hardened Codex-compliant 60-67 pipeline.
set -euo pipefail

RUN="${RUN_ROOT:?Set RUN_ROOT to 20261217_ici_atlas_v2_upstream_remediation_v1}"
PREP="${PREP_ROOT:?Set PREP_ROOT to 20261209_ici_atlas_v2_full_integration_prep_claude_v1}"
QC_DIR="$PREP/v2_candidate"
SCOPE="$RUN/cell_scope_v3_private.tsv.gz"
CONS="$RUN/v3_broad_rebuilt/consensus_final/cell_broad_consensus_private.tsv.gz"
R4_MODEL="$PREP/covarnet_pilot/r4_transfer/r4_celltypist.pkl"
S6="$RUN/scripts/stage6_hardened"
SPEC="$S6/lineage_specs.json"

ENVS="${CONDA_ENVS_DIR:?Set CONDA_ENVS_DIR to conda envs parent directory}"
PY_SCANPY="$ENVS/scanpy/bin/python"
PY_SCVI="$ENVS/scvi/bin/python"

MODE="${1:-help}"
mkdir -p "$RUN/stage6_fine" "$RUN/logs/stage6"

submit_phase1_lineage() {
  local lin="$1"
  local bsz="$2"
  local mem_asm="$3"
  local mem_harm="$4"
  local mem_cl="$5"
  local alt_res="$6"
  local mem_r4="$7"
  local gpu_dep="${8:-}"

  local out="$RUN/stage6_fine/v4_${lin}"
  mkdir -p "$out"

  # 60: Assemble leak-free lineage counts + HVG
  local j_asm
  j_asm=$(sbatch --parsable \
    --job-name="s6a_${lin}" \
    --cpus-per-task=8 --mem="${mem_asm}" --time=02:00:00 \
    --output="$RUN/logs/stage6/60_${lin}_%j.out" --error="$RUN/logs/stage6/60_${lin}_%j.err" \
    --wrap="set -euo pipefail; $PY_SCANPY -u $S6/60_lineage_assemble.py --lineage $lin --spec $SPEC $QC_DIR $SCOPE $CONS $out/assemble --seed 20261218")

  # 32: R4 CellTypist reference on CPU (parallel with scVI & Harmony)
  local j_r4
  j_r4=$(sbatch --parsable --dependency="afterok:${j_asm}" \
    --job-name="s6r4_${lin}" \
    --cpus-per-task=8 --mem="${mem_r4}" --time=03:00:00 \
    --output="$RUN/logs/stage6/32r4_${lin}_%j.out" --error="$RUN/logs/stage6/32r4_${lin}_%j.err" \
    --wrap="set -euo pipefail; $PY_SCANPY -u $PREP/scripts/32_celltypist_reference.py $QC_DIR $SCOPE $out/r4 --models $R4_MODEL --workers 8 --keep-ids $out/assemble/cell_ids_private.txt.gz")

  # 61-Harmony: Parallel Harmony comparator on CPU + 62-Harmony clustering
  local j_harm
  j_harm=$(sbatch --parsable --dependency="afterok:${j_asm}" \
    --job-name="s6hm_${lin}" \
    --cpus-per-task=24 --mem="${mem_harm}" --time=04:00:00 \
    --output="$RUN/logs/stage6/61h_${lin}_%j.out" --error="$RUN/logs/stage6/61h_${lin}_%j.err" \
    --wrap="set -euo pipefail; $PY_SCANPY -u $S6/61_lineage_scvi.py --lineage $lin $out/assemble/counts_${lin}.h5ad $out/scvi --skip-scvi --alt-harmony $out/alt_harmony --seed 20261218 && $PY_SCANPY -u $S6/62_lineage_cluster_review.py --lineage $lin --spec $SPEC $out/assemble/counts_${lin}.h5ad $out/alt_harmony $out/clusters_alt_harmony --latent-file X_harmony_${lin}.npy --res ${alt_res} --threads 24 --no-stability --seed 20261218")

  # 61-scVI: Converged GPU scVI (chained after previous GPU job if provided to guarantee deterministic order)
  local scvi_dep="afterok:${j_asm}"
  if [ -n "$gpu_dep" ]; then
    scvi_dep="afterok:${j_asm}:${gpu_dep}"
  fi
  local j_scvi
  j_scvi=$(sbatch --parsable --dependency="$scvi_dep" \
    --job-name="s6vi_${lin}" \
    --cpus-per-task=12 --mem="${mem_harm}" --gres=gpu:1 --time=08:00:00 \
    --output="$RUN/logs/stage6/61vi_${lin}_%j.out" --error="$RUN/logs/stage6/61vi_${lin}_%j.err" \
    --wrap="set -euo pipefail; $PY_SCVI -u $S6/61_lineage_scvi.py --lineage $lin $out/assemble/counts_${lin}.h5ad $out/scvi --epochs 200 --patience 15 --batch-size ${bsz} --dropout 0.1 --num-workers 4 --seed 20261218")

  # 62-scVI: Clustering + review tables + Codex 3-way ARI stability
  local j_cl
  j_cl=$(sbatch --parsable --dependency="afterok:${j_scvi}:${j_r4}" \
    --job-name="s6cl_${lin}" \
    --cpus-per-task=32 --mem="${mem_cl}" --time=04:00:00 \
    --output="$RUN/logs/stage6/62cl_${lin}_%j.out" --error="$RUN/logs/stage6/62cl_${lin}_%j.err" \
    --wrap="set -euo pipefail; $PY_SCANPY -u $S6/62_lineage_cluster_review.py --lineage $lin --spec $SPEC $out/assemble/counts_${lin}.h5ad $out/scvi $out/clusters --r4 $out/r4/calls_private --threads 32 --seed 20261218 && echo READY_FOR_MANUAL_LABELS > $out/STATUS")

  echo "LINEAGE=${lin} ASM=${j_asm} R4=${j_r4} HARM=${j_harm} SCVI=${j_scvi} CL=${j_cl}" >&2
  echo "$j_scvi"
}

case "$MODE" in
  phase1_all)
    # Shortest-first GPU chain so 4 lineages reach READY_FOR_MANUAL_LABELS within ~1h while t_nk trains!
    G1=$(submit_phase1_lineage endothelial 512  32G  48G  48G  "1.5,2.5" 48G "")
    G2=$(submit_phase1_lineage stromal     1024 48G  64G  64G  "1.5,2.5" 48G "$G1")
    G3=$(submit_phase1_lineage b_plasma    2048 64G  96G  96G  "1.5,2.5" 64G "$G2")
    G4=$(submit_phase1_lineage myeloid     2048 64G  96G  96G  "1.5,2.5" 64G "$G3")
    G5=$(submit_phase1_lineage t_nk        4096 128G 160G 160G "2.0,3.0" 96G "$G4")
    echo "GPU_CHAIN: endothelial=$G1 -> stromal=$G2 -> b_plasma=$G3 -> myeloid=$G4 -> t_nk=$G5"
    ;;
  finalize_lineage)
    LIN="${2:?lineage}"
    KEY="${3:?leiden_r2.5 or leiden_r3}"
    SUB_ARG="${4:-}"
    OUT="$RUN/stage6_fine/v4_${LIN}"
    SUB_FLAG=""
    if [ -n "$SUB_ARG" ]; then SUB_FLAG="--subclusters $SUB_ARG"; fi
    sbatch --parsable \
      --job-name="s6fn_${LIN}" \
      --cpus-per-task=16 --mem=96G --time=03:00:00 \
      --output="$RUN/logs/stage6/64_66_${LIN}_%j.out" --error="$RUN/logs/stage6/64_66_${LIN}_%j.err" \
      --wrap="set -euo pipefail; \
        $PY_SCANPY -u $S6/64_lineage_apply_labels.py --lineage $LIN --spec $SPEC $OUT/assemble/counts_${LIN}.h5ad $OUT/clusters $OUT/labels_v1 $OUT/labels_v1_out $SUB_FLAG --key $KEY --annotation-version ici_v2_remediated_20261217 && \
        $PY_SCANPY -u $S6/65_lineage_stability.py --lineage $LIN $OUT/clusters $OUT/labels_v1_out $OUT/stability_v1 --alt-clusters $OUT/clusters_alt_harmony --h5ad $OUT/assemble/counts_${LIN}.h5ad --key $KEY && \
        $PY_SCANPY -u $S6/66_lineage_unit_programs.py --lineage $LIN --spec $SPEC $QC_DIR $SCOPE $CONS $OUT/programs_v1 --fine-labels $OUT/labels_v1_out/cell_${LIN}_fine_private.tsv.gz --tissue-class tumour && \
        echo FINALIZED_V1 > $OUT/STATUS"
    ;;
  merge_atlas)
    sbatch --parsable \
      --job-name="s6mrg" \
      --cpus-per-task=16 --mem=96G --time=02:00:00 \
      --output="$RUN/logs/stage6/67_merge_%j.out" --error="$RUN/logs/stage6/67_merge_%j.err" \
      --wrap="set -euo pipefail; $PY_SCANPY -u $S6/67_merge_atlas_labels.py $CONS $RUN/stage6_fine/merged_atlas_v1 \
        --lineage t_nk=$RUN/stage6_fine/v4_t_nk/labels_v1_out/cell_t_nk_fine_private.tsv.gz \
        --lineage myeloid=$RUN/stage6_fine/v4_myeloid/labels_v1_out/cell_myeloid_fine_private.tsv.gz \
        --lineage b_plasma=$RUN/stage6_fine/v4_b_plasma/labels_v1_out/cell_b_plasma_fine_private.tsv.gz \
        --lineage stromal=$RUN/stage6_fine/v4_stromal/labels_v1_out/cell_stromal_fine_private.tsv.gz \
        --lineage endothelial=$RUN/stage6_fine/v4_endothelial/labels_v1_out/cell_endothelial_fine_private.tsv.gz \
        --stability t_nk=$RUN/stage6_fine/v4_t_nk/stability_v1/label_stability_tier.tsv \
        --stability myeloid=$RUN/stage6_fine/v4_myeloid/stability_v1/label_stability_tier.tsv \
        --stability b_plasma=$RUN/stage6_fine/v4_b_plasma/stability_v1/label_stability_tier.tsv \
        --stability stromal=$RUN/stage6_fine/v4_stromal/stability_v1/label_stability_tier.tsv \
        --stability endothelial=$RUN/stage6_fine/v4_endothelial/stability_v1/label_stability_tier.tsv \
        --annotation-version ici_v2_remediated_20261217"
    ;;
  *)
    echo "Usage: $0 {phase1_all | finalize_lineage LINEAGE KEY [SUB_DIR] | merge_atlas}"
    exit 1
    ;;
esac
