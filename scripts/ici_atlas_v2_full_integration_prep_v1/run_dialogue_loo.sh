#!/bin/bash
# DIALOGUE leave-one-source-out refits (pre-registered 2026-12-11), centered variant, then export + tests. usage: run_dialogue_loo.sh RUN ENVROOT CLINICAL_MANIFEST
set -u; cd "$1"; env=$2; L=$3; P=dialogue_pilot/loo; mkdir -p $P logs
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
echo FIT > $P/STATUS
for s in GSE246613 GSE286827 GSE236581 GSE241934; do
  ( "$env/mofacell_dialogue_r/bin/Rscript" --vanilla scripts/22_dialogue_fit.R dialogue_pilot/input centered $P/minus_$s 5 $s > logs/22_dialogue_loo_$s.log 2>&1 \
    && "$env/mofacell_dialogue_r/bin/Rscript" --vanilla scripts/23_dialogue_export.R $P/minus_$s/result.rds $P/minus_$s/mcp_genes.tsv >> logs/22_dialogue_loo_$s.log 2>&1 \
    && "$env/scanpy/bin/python" scripts/24_dialogue_tests.py dialogue_pilot/input centered $P/minus_$s/mcp_genes.tsv covarnet_pilot/frequency/unit_metadata.tsv $L covarnet_pilot/fit_author_zero/export_K08/H.tsv $P/minus_$s/tests > logs/24_dialogue_loo_$s.log 2>&1 \
    && echo DONE_$s >> $P/STATUS || echo FAILED_$s >> $P/STATUS ) &
done
wait; echo ALL_FINISHED >> $P/STATUS
