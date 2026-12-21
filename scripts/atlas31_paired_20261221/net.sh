#!/bin/bash
set -eu
umask 077
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
d=$1
mkdir -p "$d/rank"
ln -s ../K05.tsv ../K05.rds "$d/rank/"
sed 's/RANKS <- 2:20/RANKS <- 5L/' covarnet/code/assemble.R > "$d/fixed.R"
../miniconda3/envs/scrna_r/bin/Rscript --vanilla "$d/fixed.R" "$d" covarnet/code/author_CoVarNet_e59b314.R "$d/assemble" 20261221 5
