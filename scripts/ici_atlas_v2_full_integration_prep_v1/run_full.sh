#!/usr/bin/env bash
# usage: run_full.sh DEDUP_RUN PREP_RUN ENVROOT MODE TAG
set -uo pipefail
dedup=$1; run=$2; env=$3; mode=$4; tag=$5
cd "$run"; mkdir -p "full_$tag" logs
export TMPDIR="$run/logs" NUMBA_CACHE_DIR="$run/logs/numba" MPLCONFIGDIR="$run/logs/mpl" XDG_CACHE_HOME="$run/logs/cache" OMP_NUM_THREADS=16
h5="full_$tag/counts_hvg.h5ad"
if [[ ! -s "$h5" ]]; then
  "$env/scanpy/bin/python" scripts/02_assemble_counts.py "$dedup" "$run" "$h5" --mode "$mode" --hvg 4000 --hvg-cells 20000 > "logs/02_full_$tag.log" 2>&1 || { echo ASSEMBLE_FAILED > "full_$tag/STATUS"; exit 1; }
fi
echo ASSEMBLED > "full_$tag/STATUS"
"$env/scvi/bin/python" scripts/03_scvi_scanvi.py "$h5" "full_$tag/scvi" --epochs 12 --scanvi-epochs 6 --batch-size 2048 > "logs/03_full_$tag.log" 2>&1 &
p1=$!
"$env/scanpy/bin/python" scripts/04_harmony_overview.py "$h5" "full_$tag/harmony" --threads 32 > "logs/04_full_$tag.log" 2>&1 &
p2=$!
wait $p1; r1=$?; wait $p2; r2=$?
echo "DONE scvi_exit=$r1 harmony_exit=$r2" > "full_$tag/STATUS"
