#!/bin/bash
set -eu
umask 077
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
d=$1
../miniconda3/envs/scanpy/bin/python "$d/prep.py"
../miniconda3/envs/scrna_r/bin/Rscript --vanilla covarnet/code/rank.R "$d/frequency.tsv" "$d" 5
