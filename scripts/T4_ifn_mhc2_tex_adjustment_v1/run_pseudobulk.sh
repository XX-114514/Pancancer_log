#!/usr/bin/env bash
# usage: run_pseudobulk.sh <zarr> <malignancy_dir> <r4_labels> <out> <nproc> ; thread caps prevent hitting the user process limit
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLOSC_NTHREADS=1
here=$(cd "$(dirname "$0")" && pwd)
exec nice -n 10 "${PYTHON:-python}" "$here/pseudobulk.py" "$@"
