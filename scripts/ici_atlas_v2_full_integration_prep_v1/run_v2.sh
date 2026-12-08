#!/usr/bin/env bash
# Freeze-candidate v2 chain: (wait for 05 QC/doublet pass) -> 06 scope + assemble -> 07 backbone scANVI + mapping -> 08 method benchmark
# usage: run_v2.sh PREP_RUN ENVROOT GSE206325_SAMPLE_TSV
set -uo pipefail
run=$1; env=$2; s206=$3; v=v2_candidate
cd "$run"; export TMPDIR="$run/logs" NUMBA_CACHE_DIR="$run/logs/numba" MPLCONFIGDIR="$run/logs/mpl" XDG_CACHE_HOME="$run/logs/cache"
while pgrep -f 05_qc_doublet_pass.py > /dev/null; do sleep 120; done
grep -q '^DONE 24' logs/05_qc_v2.log || { echo QC_PASS_FAILED > $v/STATUS; exit 1; }
echo QC_DONE > $v/STATUS
"$env/scanpy/bin/python" scripts/06_scope_and_assemble_v2.py "$run" "$run/$v" "$s206" "$run/$v" > logs/06_v2.log 2>&1 || { echo ASSEMBLE_FAILED > $v/STATUS; exit 1; }
echo ASSEMBLED > $v/STATUS
"$env/scvi/bin/python" scripts/07_backbone_scanvi_map.py $v/counts_hvg_v2.h5ad $v/scanvi_map --epochs 30 --scanvi-epochs 15 --query-epochs 10 > logs/07_v2.log 2>&1 &
p1=$!
"$env/scanpy/bin/python" scripts/08_method_benchmark.py embed $v/counts_hvg_v2.h5ad $v/benchmark > logs/08_embed_v2.log 2>&1; r2=$?
wait $p1; r1=$?
r3=NA; if [[ $r1 == 0 && $r2 == 0 ]]; then "$env/scvi/bin/python" scripts/08_method_benchmark.py score $v/scanvi_map $v/benchmark > logs/08_score_v2.log 2>&1; r3=$?; fi
echo "DONE map_exit=$r1 embed_exit=$r2 score_exit=$r3" > $v/STATUS
