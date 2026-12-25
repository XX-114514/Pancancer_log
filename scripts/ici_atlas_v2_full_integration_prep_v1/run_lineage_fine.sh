#!/usr/bin/env bash
# Phase 1 of config-driven lineage fine annotation (stops before manual labeling):
#   60 assemble -> (61 converged scVI + alt Harmony || 32 R4 CellTypist) -> 62 scVI cluster review + 62 alt Harmony clusters.
# usage: run_lineage_fine.sh LINEAGE RUN_DIR ENVS_DIR OUT_SUBDIR [smoke]
# Example: bash scripts/run_lineage_fine.sh myeloid "$RUN_ROOT" "$ENVS_DIR" v4_myeloid smoke
set -uo pipefail
lin=${1:?lineage name: myeloid|b_plasma|stromal|endothelial}
run=${2:?run dir}
env=${3:?envs dir}
o=${4:?output subdir}
smoke=${5:-}

cd "$run"
mkdir -p "$o" logs
export TMPDIR="$run/logs" NUMBA_CACHE_DIR="$run/logs/numba" MPLCONFIGDIR="$run/logs/mpl" XDG_CACHE_HOME="$run/logs/cache"
R4=covarnet_pilot/r4_transfer/r4_celltypist.pkl
SPEC=scripts/lineage_specs.json

if [[ -n "$smoke" ]]; then
  A60="--max-per-pointer 2000 --hvg-cells 2000"
  A61="--epochs 3 --patience 3"
  W=4
  A62="--sub 20000 --res 0.8,1.5 --threads 16"
  ALT_RES="1.5"
else
  A60="--strict-markers"
  A61="--epochs 200 --patience 15"
  W=12
  A62="--sub 250000 --res 0.8,1.5,2.5 --threads 32"
  ALT_RES="2.5"
fi

st() { echo "$1 $(date -u +%FT%TZ)" > "$o/STATUS"; }
tag=$(basename "$o")

st ASSEMBLE
"$env/scanpy/bin/python" scripts/60_lineage_assemble.py --lineage "$lin" --spec "$SPEC" \
  v2_candidate v2_candidate/cell_scope_private.tsv.gz v3_annotation/consensus/cell_broad_consensus_private.tsv.gz \
  "$o/assemble" $A60 > "logs/60_${tag}.log" 2>&1 || { st ASSEMBLE_FAILED; exit 1; }

st SCVI_HARMONY_AND_R4
"$env/scvi/bin/python" scripts/61_lineage_scvi.py --lineage "$lin" \
  "$o/assemble/counts_${lin}.h5ad" "$o/scvi" $A61 \
  > "logs/61_${tag}.log" 2>&1 & p61=$!
"$env/scanpy/bin/python" scripts/61_lineage_scvi.py --lineage "$lin" \
  "$o/assemble/counts_${lin}.h5ad" "$o/scvi" --skip-scvi --alt-harmony "$o/alt_harmony" \
  > "logs/61h_${tag}.log" 2>&1 & p61h=$!
"$env/scanpy/bin/python" scripts/32_celltypist_reference.py \
  v2_candidate v2_candidate/cell_scope_private.tsv.gz "$o/r4" \
  --models "$R4" --workers "$W" --keep-ids "$o/assemble/cell_ids_private.txt.gz" \
  > "logs/32r4_${tag}.log" 2>&1 & p32=$!
wait $p61; e61=$?
wait $p61h; e61h=$?
wait $p32; e32=$?
[[ $e61 -eq 0 ]] || { st "SCVI_FAILED exit=$e61"; exit 1; }
[[ $e61h -eq 0 ]] || echo "alt_harmony failed exit=$e61h; proceeding without Harmony comparator" >> "$o/STATUS.note"
r4arg="--r4 $o/r4/calls_private"
[[ $e32 -eq 0 ]] || { r4arg=""; echo "R4 failed exit=$e32; clustering without R4" >> "$o/STATUS.note"; }

st CLUSTER_SCVI
"$env/scanpy/bin/python" scripts/62_lineage_cluster_review.py --lineage "$lin" --spec "$SPEC" \
  "$o/assemble/counts_${lin}.h5ad" "$o/scvi" "$o/clusters" $r4arg $A62 \
  > "logs/62_${tag}.log" 2>&1 || { st CLUSTER_SCVI_FAILED; exit 1; }

if [[ -f "$o/alt_harmony/X_harmony_${lin}.npy" ]]; then
  st CLUSTER_ALT_HARMONY
  "$env/scanpy/bin/python" scripts/62_lineage_cluster_review.py --lineage "$lin" --spec "$SPEC" \
    "$o/assemble/counts_${lin}.h5ad" "$o/alt_harmony" "$o/clusters_alt_harmony" \
    --latent-file "X_harmony_${lin}.npy" --res "$ALT_RES" --threads 16 --no-stability \
    > "logs/62alt_${tag}.log" 2>&1 || { echo "alt_harmony cluster failed" >> "$o/STATUS.note"; }
fi

st READY_FOR_MANUAL_LABELS
