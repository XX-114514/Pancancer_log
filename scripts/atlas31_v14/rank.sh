#!/bin/bash
# one rank per array task; ranks.txt holds "design K". usage: rank.sh BASE
set -euo pipefail
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
cd "$1"
read -r D K < <(sed -n "${SLURM_ARRAY_TASK_ID}p" ranks.txt)
"$1/../miniconda3/envs/scrna_r/bin/Rscript" --vanilla code/rank.R "$D/frequency.tsv" "$D/rank" "$K"
