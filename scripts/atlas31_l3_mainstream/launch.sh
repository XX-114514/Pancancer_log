#!/bin/bash
# usage: launch.sh graph|deep|R script args...   (cwd = v3.1 root)
set -euo pipefail
umask 077
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=4" JAX_PLATFORMS=cpu TF_NUM_INTRAOP_THREADS=4
if [[ $1 == R ]]; then shift; exec integration_env_r_v2/Rscript "$@"; fi
if [[ $1 == deep_gpu ]]; then unset JAX_PLATFORMS; set -- deep "${@:2}"; fi
exec integration_env_py_v2/run "$1" -u "${@:2}"
