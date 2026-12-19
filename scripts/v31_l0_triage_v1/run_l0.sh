#!/bin/bash
# Run from the v3.1 root. Usage: run_l0.sh units test|all | merge | summary  (L0_SCRIPT=l0_coexp2.py: units test|all | restatus)
set -euo pipefail
umask 077
L=${L0_DIR:-$(dirname "$(realpath "$0")")}  # sbatch runs a spooled copy: pass L0_DIR
: "${V2_DIR:?set V2_DIR to the V2 run directory}"; export V2_DIR
export L0_OUT="$L/out"
T=${BLAS_THREADS:-1}
export OPENBLAS_NUM_THREADS=$T MKL_NUM_THREADS=$T OMP_NUM_THREADS=$T NUMBA_NUM_THREADS=1
mkdir -p "$L0_OUT"
exec integration_env_py_v2/run graph -u "$L/${L0_SCRIPT:-l0_triage.py}" "$@"
