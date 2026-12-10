#!/bin/bash
# DIALOGUE pilot chain: prepare -> read-back -> fit (centered, raw in parallel). usage: run_dialogue.sh RUN ENVROOT
set -u; cd "$1"; env=$2; P=dialogue_pilot; mkdir -p $P logs
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
echo PREPARE > $P/STATUS
"$env/scanpy/bin/python" scripts/20_dialogue_prepare.py v2_candidate/cell_scope_private.tsv.gz covarnet_pilot/r4_transfer/node_calls_pool_private.tsv.gz covarnet_pilot/fit_author_zero/export/H.tsv v2_candidate $P/input > logs/20_dialogue_prepare.log 2>&1 || { echo PREPARE_FAILED > $P/STATUS; exit 1; }
"$env/scanpy/bin/python" scripts/21_dialogue_readback.py v2_candidate/cell_scope_private.tsv.gz v2_candidate $P/input > logs/21_dialogue_readback.log 2>&1
grep -q "READBACK PASS" logs/21_dialogue_readback.log || { echo READBACK_FAILED > $P/STATUS; exit 1; }
echo FIT > $P/STATUS
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
for v in centered raw; do "$env/mofacell_dialogue_r/bin/Rscript" --vanilla scripts/22_dialogue_fit.R $P/input $v $P/fit_$v 5 > logs/22_dialogue_fit_$v.log 2>&1 & done
wait
echo "DONE $(grep -l FIT_DONE logs/22_dialogue_fit_*.log 2>/dev/null | wc -l) fits" > $P/STATUS
