#!/usr/bin/env bash
# v3 annotation chain: wait for 30 (label-free scVI latent) -> 31 clustering + marker calls. 32 CellTypist is launched separately (CPU).
set -uo pipefail
run=$1; env=$2; cd "$run"; export TMPDIR="$run/logs" NUMBA_CACHE_DIR="$run/logs/numba" MPLCONFIGDIR="$run/logs/mpl" XDG_CACHE_HOME="$run/logs/cache"
while pgrep -f 30_scvi_map_all.py > /dev/null; do sleep 60; done
[[ -s v3_annotation/scvi_all/receipt.json ]] || { echo SCVI_MAP_FAILED > v3_annotation/STATUS; exit 1; }
echo LATENT_DONE > v3_annotation/STATUS
"$env/scanpy/bin/python" scripts/31_cluster_marker_annotate.py v2_candidate/counts_hvg_v2.h5ad v3_annotation/scvi_all v3_annotation/clusters --sub 600000 --res 1.0,2.0 --threads 32 > logs/31_v3.log 2>&1
echo "CLUSTER_DONE exit=$?" > v3_annotation/STATUS
