#!/usr/bin/env bash
# main + three sensitivity fits; same commands as the tme_v1 pilot, on the six-view pseudobulk
set -x
R=${PANCANCER_ROOT}/Project_v5/runs/20261208_integration_v2_MOFAcell_malignant_view_v1
PY=${CONDA_ROOT}/envs/mofacell_dialogue/bin/python
cd $R/scripts
$PY -W ignore 02_fit_eval.py --pb $R/pseudobulk --layer decontx --out $R/results/main --nperm 200 --nproc 32 > $R/logs/02_main.log 2>&1 &
$PY -W ignore 02_fit_eval.py --pb $R/pseudobulk --layer decontx --out $R/results/sens1_mincells50 --min-cells 50 --nperm 200 --nproc 32 > $R/logs/sens1.log 2>&1 &
$PY -W ignore 02_fit_eval.py --pb $R/pseudobulk --layer counts --out $R/results/sens2_counts --nperm 200 --nproc 32 > $R/logs/sens2.log 2>&1 &
$PY -W ignore 02_fit_eval.py --pb $R/pseudobulk --layer decontx --out $R/results/sens3_patient --sample-key patient_id --nperm 200 --nproc 32 > $R/logs/sens3.log 2>&1 &
wait
echo ALLDONE
