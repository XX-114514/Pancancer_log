#!/usr/bin/env bash
# usage: run_fits.sh <tasks.txt> <frequency.tsv> <unit_metadata.tsv> <author.R> <out_root> <parallel>
set -uo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
here=$(cd "$(dirname "$0")" && pwd); R=${RSCRIPT:-Rscript}
mkdir -p "$5/_logs"
awk "{print NR\"\t\"\$0}" "$1" | xargs -P "$6" -d "\n" -I{} sh -c "set -- {}; n=\$1; shift; nice -n 10 $R --vanilla $here/fit_one.R $2 $3 $4 $5 \$@ > $5/_logs/task-\$n.out 2>&1"
echo FITS_DONE "$1"
