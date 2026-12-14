#!/bin/bash
# Slurm chain for the integration_v2 method benchmark. Run from the work dir.
set -euo pipefail
W=/data4/01.projects/USER002/01.xiongxin/from_WEHI_20261107/integration_benchmark_20261213
E=/data4/01.projects/USER002/01.xiongxin/miniconda3/envs
cd $W; mkdir -p logs models scib
S="$E/scanpy/bin/python"; V="$E/scvi/bin/python"
sub(){ sbatch --parsable -D $W/code -o $W/logs/%x_%j.log "$@"; }
J1=$(sub -J ib_prep -c 24 --mem=320G --wrap "$S prep.py")
J2=$(sub -J ib_scvi -c 16 --mem=220G --gres=gpu:1 -d afterok:$J1 --wrap "$V scvi_train.py")
J3=$(sub -J ib_bbknn -c 32 --mem=260G -d afterok:$J1 --wrap "NUMBA_NUM_THREADS=32 $S umap_emb.py bbknn")
J4=$(sub -J ib_umap_pca -c 32 --mem=160G -d afterok:$J1 --wrap "NUMBA_NUM_THREADS=32 $S umap_emb.py pca")
J5=$(sub -J ib_combat -c 32 --mem=620G -d afterok:$J1 --wrap "OMP_NUM_THREADS=32 $S combat_run.py")
J6=$(sub -J ib_umap_scvi -c 32 --mem=160G -d afterok:$J2 --wrap "NUMBA_NUM_THREADS=32 $S umap_emb.py scvi")
J7=$(sub -J ib_umap_combat -c 32 --mem=160G -d afterok:$J5 --wrap "NUMBA_NUM_THREADS=32 $S umap_emb.py combat")
J8=$(sub -J ib_bbknn_sub -c 8 --mem=60G -d afterok:$J1 --wrap "$S bbknn_subset.py")
J9=$(sub -J ib_scib -c 32 --mem=240G -d afterok:$J2:$J5:$J8 --wrap "$V scib_eval.py")
echo "$J1 $J2 $J3 $J4 $J5 $J6 $J7 $J8 $J9" | tee $W/logs/jobids.txt
