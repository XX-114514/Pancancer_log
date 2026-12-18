#!/bin/bash
# Usage (from the v3.1 project root): sbatch [--export=ALL,PILOT=N] atlas31_bbknn_v1/run_stage.sh project|annotate
set -eu
umask 077
export PYTHONPATH="$PWD/atlas31:$PWD/atlas31_bbknn_v1" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
case "$1" in
  project)  exec ~/01.xiongxin/miniconda3/envs/scanpy/bin/python -u atlas31_bbknn_v1/project_bbknn.py "${SLURM_CPUS_PER_TASK:-24}" ;;
  annotate) exec ~/01.xiongxin/miniconda3/envs/scanpy/bin/python -u atlas31_bbknn_v1/annotate_bbknn.py "${SLURM_CPUS_PER_TASK:-12}" ;;
  *) echo "unknown stage $1" >&2; exit 2 ;;
esac
