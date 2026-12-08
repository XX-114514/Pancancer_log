#!/usr/bin/env bash
# usage: run_ranks.sh <design_dir> ; fits K=2..20 in parallel, one core each
set -euo pipefail
d=$1; here=$(cd "$(dirname "$0")" && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
R=${RSCRIPT:-Rscript}   # R >= 4.3 with the NMF package
mkdir -p "$d/rank" "$d/rank_logs"
seq 2 20 | xargs -P 19 -I{} sh -c "$R --vanilla $here/rank.R $d/frequency.tsv $d/rank {} > $d/rank_logs/rank-{}.out 2>&1"
echo RANKS_DONE "$d"
