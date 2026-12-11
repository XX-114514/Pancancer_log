#!/bin/bash
#SBATCH -J malprog
#SBATCH -o ${SPATIAL_ROOT}/spatial_xenium/analysis/malignant_programs_x_modules_v1/logs/%x-%A_%a.out
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
cd ${SPATIAL_ROOT}/spatial_xenium/analysis/malignant_programs_x_modules_v1/code
exec ${SPATIAL_ROOT}/pancancer/envs/conda/scanpy/bin/python -u $1 $SLURM_ARRAY_TASK_ID $SLURM_CPUS_PER_TASK
