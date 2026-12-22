#!/bin/bash
# one fit per array task; mofa.txt holds "out K seed permute_seed drop_source". usage: mofa.sh BASE
set -euo pipefail
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
cd "$1"
read -r O K S P D < <(sed -n "${SLURM_ARRAY_TASK_ID}p" mofa.txt)
[[ ! -e $O/complete.json ]] || exit 0
"$1/../miniconda3/envs/mofacell_dialogue_r/bin/Rscript" --vanilla code/mofa_run.R mofa_input "$O" "$K" "$S" source_centered "$P" "$D"
