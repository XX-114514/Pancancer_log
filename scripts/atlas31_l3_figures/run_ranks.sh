#!/usr/bin/env bash
# usage: run_ranks.sh <design>   — fits K=2..20 (30 starts each) with the frozen author nsNMF code.
set -euo pipefail
umask 077
W=<PANCANCER_DATA4>/atlas31_l3_figures_20261220/covarnet
d=$W/$1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
R=<PANCANCER_DATA4>/miniconda3/envs/scrna_r/bin/Rscript
mkdir -p "$d/rank" "$d/rank_logs"
seq 2 20 | xargs -P 10 -I{} sh -c "$R --vanilla $W/code/rank.R $d/frequency.tsv $d/rank {} > $d/rank_logs/rank-{}.out 2>&1 || echo FAILED_K{} >> $d/rank_logs/failures"
echo "RANKS_DONE $1 ok=$(ls $d/rank/*.tsv 2>/dev/null | wc -l)/19 failures=$(wc -l < $d/rank_logs/failures 2>/dev/null || echo 0)"
