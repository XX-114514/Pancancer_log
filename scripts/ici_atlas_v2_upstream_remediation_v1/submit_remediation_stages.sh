#!/usr/bin/env bash
# Helper to submit Option A remediation stages via SLURM.
# Stages are designed to be run sequentially with inspection gates between them.
set -euo pipefail

RUN="${RUN_DIR:?Set RUN_DIR to 20261217_ici_atlas_v2_upstream_remediation_v1}"
RUNS_BASE="${PANCANCER_RUNS_ROOT:?Set PANCANCER_RUNS_ROOT to Project_v5/runs}"
DEDUP="$RUNS_BASE/20261207_immune_atlas_v2_ici_dedup_qc_v1"
PREP="$RUNS_BASE/20261209_ici_atlas_v2_full_integration_prep_claude_v1"
RECON="$RUNS_BASE/20261210_ici_cohort_reconciliation_v1/verified_private/candidate_sample_corrections_private.tsv.gz"
S206="$RUNS_BASE/20261207_ici_atlas_v2_P2_download/recovery_20261207_eaxAE0/metadata/GSE206325_author_sample_metadata_private.tsv"

ENVS="${CONDA_ENVS_DIR:?Set CONDA_ENVS_DIR to conda envs parent directory}"
PY_SCANPY="$ENVS/scanpy/bin/python"
PY_SCVI="$ENVS/scvi/bin/python"
R_DECONTX="$ENVS/decontx_r/bin/Rscript"

STAGE="${1:-help}"
mkdir -p "$RUN/logs"

case "$STAGE" in
  a1)
    sbatch --parsable \
      --job-name=iciA1_qc \
      --cpus-per-task=16 --mem=64G --time=04:00:00 \
      --output="$RUN/logs/a1_qc_%j.out" --error="$RUN/logs/a1_qc_%j.err" \
      --wrap="set -euo pipefail; $PY_SCANPY -u $RUN/scripts/01_qc_mask_scrublet_v3.py $DEDUP $PREP $RUN --workers 8 --cap 0.25 --min-scrub-small 50"
    ;;
  a2_smoke)
    JOB_ID="${2:-0}"
    sbatch --parsable \
      --job-name=iciA2_smk \
      --cpus-per-task=4 --mem=16G --time=01:00:00 \
      --output="$RUN/logs/a2_smoke_%j.out" --error="$RUN/logs/a2_smoke_%j.err" \
      --wrap="set -euo pipefail; $PY_SCANPY -u $RUN/scripts/02_decontx_worker.py --manifest $RUN/tables/decontx_library_manifest.tsv --panel-tsv $PREP/v2_candidate/tables/gene_panel_v2.tsv --panel-dir $PREP/v2_candidate/counts_panel --qc-dir $RUN/qc_v3_private --out-dir $RUN --rscript $R_DECONTX --decontx-r $RUN/scripts/decontx_lib.R --only-job $JOB_ID --r-threads 2"
    ;;
  a2_array)
    NUM_SHARDS="${2:-32}"
    MAX_CONC="${3:-24}"
    LAST_IDX=$((NUM_SHARDS - 1))
    sbatch --parsable \
      --job-name=iciA2_dx \
      --array="0-${LAST_IDX}%${MAX_CONC}" \
      --cpus-per-task=2 --mem=8G --time=12:00:00 \
      --output="$RUN/logs/a2_dx_%A_%a.out" --error="$RUN/logs/a2_dx_%A_%a.err" \
      --wrap="set -euo pipefail; $PY_SCANPY -u $RUN/scripts/02_decontx_worker.py --manifest $RUN/tables/decontx_library_manifest.tsv --panel-tsv $PREP/v2_candidate/tables/gene_panel_v2.tsv --panel-dir $PREP/v2_candidate/counts_panel --qc-dir $RUN/qc_v3_private --out-dir $RUN --rscript $R_DECONTX --decontx-r $RUN/scripts/decontx_lib.R --shard-index \$SLURM_ARRAY_TASK_ID --num-shards $NUM_SHARDS --r-threads 2"
    ;;
  a2b_merge)
    DEP="${2:-}"
    DEP_FLAG=""
    if [ -n "$DEP" ]; then DEP_FLAG="--dependency=afterok:${DEP}"; fi
    sbatch --parsable $DEP_FLAG \
      --job-name=iciA2b_mg \
      --cpus-per-task=8 --mem=48G --time=02:00:00 \
      --output="$RUN/logs/a2b_merge_%j.out" --error="$RUN/logs/a2b_merge_%j.err" \
      --wrap="set -euo pipefail; $PY_SCANPY -u $RUN/scripts/02b_decontx_merge.py $RUN"
    ;;
  a3)
    DEP="${2:-}"
    DEP_FLAG=""
    if [ -n "$DEP" ]; then DEP_FLAG="--dependency=afterok:${DEP}"; fi
    sbatch --parsable $DEP_FLAG \
      --job-name=iciA3_asm \
      --cpus-per-task=16 --mem=128G --time=04:00:00 \
      --output="$RUN/logs/a3_asm_%j.out" --error="$RUN/logs/a3_asm_%j.err" \
      --wrap="set -euo pipefail; $PY_SCANPY -u $RUN/scripts/03_scope_and_assemble_v3.py $PREP $RUN $S206 $RECON --hvg 4000 --hvg-cells 30000 --seed 20261217"
    ;;
  a4_scvi)
    DEP="${2:-}"
    DEP_FLAG=""
    if [ -n "$DEP" ]; then DEP_FLAG="--dependency=afterok:${DEP}"; fi
    sbatch --parsable $DEP_FLAG \
      --job-name=iciA4_scvi \
      --cpus-per-task=16 --mem=160G --gres=gpu:1 --time=12:00:00 \
      --output="$RUN/logs/a4_scvi_%j.out" --error="$RUN/logs/a4_scvi_%j.err" \
      --wrap="set -euo pipefail; $PY_SCVI -u $RUN/scripts/04_scvi_converged_v3.py $RUN/counts_hvg_v3.h5ad $RUN/scvi_v3 --epochs 150 --patience 15 --query-epochs 40 --query-patience 8 --batch-size 4096 --dropout 0.1 --num-workers 4 --seed 20261217"
    ;;
  a4b_bench)
    DEP_ASM="${2:-}"
    DEP_SCVI="${3:-}"
    F1=""
    if [ -n "$DEP_ASM" ]; then F1="--dependency=afterok:${DEP_ASM}"; fi
    J_EMB=$(sbatch --parsable $F1 \
      --job-name=iciA4b_em \
      --cpus-per-task=16 --mem=64G --time=02:00:00 \
      --output="$RUN/logs/a4b_embed_%j.out" --error="$RUN/logs/a4b_embed_%j.err" \
      --wrap="set -euo pipefail; $PY_SCANPY -u $RUN/scripts/05_benchmark_v3.py embed $RUN/counts_hvg_v3.h5ad $RUN/benchmark_v3 --cap 1500 --threads 16 --seed 20261217")
    DEP_STR="afterok:${J_EMB}"
    if [ -n "$DEP_SCVI" ]; then DEP_STR="${DEP_STR}:${DEP_SCVI}"; fi
    J_SCR=$(sbatch --parsable --dependency="$DEP_STR" \
      --job-name=iciA4b_sc \
      --cpus-per-task=16 --mem=96G --time=04:00:00 \
      --output="$RUN/logs/a4b_score_%j.out" --error="$RUN/logs/a4b_score_%j.err" \
      --wrap="set -euo pipefail; $PY_SCVI -u $RUN/scripts/05_benchmark_v3.py score $RUN/scvi_v3 $RUN/benchmark_v3 --threads 16")
    echo "${J_EMB}:${J_SCR}"
    ;;
  a4_query_fix)
    DEP="${2:-}"
    DEP_FLAG=""
    if [ -n "$DEP" ]; then DEP_FLAG="--dependency=afterok:${DEP}"; fi
    sbatch --parsable $DEP_FLAG \
      --job-name=iciA4_qfx \
      --cpus-per-task=16 --mem=160G --gres=gpu:1 --time=04:00:00 \
      --output="$RUN/logs/a4_qfix_%j.out" --error="$RUN/logs/a4_qfix_%j.err" \
      --wrap="set -euo pipefail; $PY_SCVI -u $RUN/scripts/04_scvi_converged_v3.py $RUN/counts_hvg_v3.h5ad $RUN/scvi_v3 --query-only --query-epochs 40 --query-patience 8 --batch-size 4096 --num-workers 4 --seed 20261217"
    ;;
  a5_ct_patch)
    sbatch --parsable \
      --job-name=iciA5_ct \
      --cpus-per-task=8 --mem=32G --time=01:00:00 \
      --output="$RUN/logs/a5_ct_patch_%j.out" --error="$RUN/logs/a5_ct_patch_%j.err" \
      --wrap="set -euo pipefail; $PY_SCANPY -u $RUN/scripts/07a_find_missing_ct.py $RUN/scvi_v3/cell_order_private.txt.gz $PREP/v3_annotation/celltypist $RUN/tables/missing_celltypist_ids_private.txt && if [ -s $RUN/tables/missing_celltypist_ids_private.txt ]; then $PY_SCANPY -u $PREP/scripts/32_celltypist_reference.py $PREP/v2_candidate $RUN/cell_scope_v3_private.tsv.gz $RUN/celltypist_patch --models Immune_All_High,Immune_All_Low --workers 8 --keep-ids $RUN/tables/missing_celltypist_ids_private.txt; else mkdir -p $RUN/celltypist_patch/calls_private; fi"
    ;;
  a5_cluster)
    DEP="${2:-}"
    DEP_FLAG=""
    if [ -n "$DEP" ]; then DEP_FLAG="--dependency=afterok:${DEP}"; fi
    sbatch --parsable $DEP_FLAG \
      --job-name=iciA5_cl \
      --cpus-per-task=32 --mem=160G --time=06:00:00 \
      --output="$RUN/logs/a5_cluster_%j.out" --error="$RUN/logs/a5_cluster_%j.err" \
      --wrap="set -euo pipefail; $PY_SCANPY -u $RUN/scripts/06_cluster_and_stability_v3.py $RUN/counts_hvg_v3.h5ad $RUN/scvi_v3 $RUN/v3_broad_rebuilt/clusters --sub 600000 --res 1.0,2.0 --threads 32 --seed1 20261217 --seed2 20261218"
    ;;
  a5b_consensus)
    DEP="${2:-}"
    DEP_FLAG=""
    if [ -n "$DEP" ]; then DEP_FLAG="--dependency=afterok:${DEP}"; fi
    sbatch --parsable $DEP_FLAG \
      --job-name=iciA5b_cn \
      --cpus-per-task=16 --mem=96G --time=02:00:00 \
      --output="$RUN/logs/a5b_consensus_%j.out" --error="$RUN/logs/a5b_consensus_%j.err" \
      --wrap="set -euo pipefail; $PY_SCANPY -u $RUN/scripts/07_consensus_broad_v3.py $RUN/v3_broad_rebuilt/clusters $PREP/v3_annotation/celltypist $RUN/v3_broad_rebuilt/consensus --extra-celltypist $RUN/celltypist_patch --key leiden_r2 --min-ct-frac 0.50"
    ;;
  *)
    echo "Usage: $0 {a1|a2_smoke [JOB_ID]|a2_array [SHARDS] [CONC]|a2b_merge [DEP]|a3 [DEP]|a4_scvi [DEP]|a4b_bench [DEP_ASM] [DEP_SCVI]|a5_cluster [DEP]|a5b_consensus [DEP]}"
    exit 1
    ;;
esac
