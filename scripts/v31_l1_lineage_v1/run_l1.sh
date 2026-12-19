#!/usr/bin/env bash
# Execute from the v3.1 root. sbatch runs a spooled copy, so pass L1_DIR explicitly.
set -euo pipefail
L=${L1_DIR:-$(dirname "$(realpath "$0")")}
: "${V2_DIR:?set V2_DIR}"; : "${L0_DIR:?set L0_DIR}"
export V2_DIR L0_DIR L1_OUT="$L/out"
T=${BLAS_THREADS:-1}; export OPENBLAS_NUM_THREADS=$T MKL_NUM_THREADS=$T OMP_NUM_THREADS=$T NUMBA_NUM_THREADS=1
mkdir -p "$L1_OUT"
exec integration_env_py_v2/run graph -u "$L/l1_lineage.py" "$@"
