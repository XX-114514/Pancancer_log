#!/usr/bin/env bash
# usage: run_scoring.sh <integration_v2.zarr> <malignancy_v1_dir> <MP_long.tsv> <out_dir> <nproc>
# Thread caps matter: without them each worker opens one BLAS thread per core and the user process limit is hit.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLOSC_NTHREADS=1
here=$(cd "$(dirname "$0")" && pwd)
exec nice -n 10 "${PYTHON:-python}" "$here/score_mp_all.py" "$@"
