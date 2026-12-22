#!/bin/bash
# P3: CM03 communication, per docs/ATLAS31_V14_CM03_COMMUNICATION_PREREG_20261223.md.
# usage: comm.sh BASE V31ROOT   (V31ROOT is the preannotation v3.1 root, the cwd base3.py expects)
set -eo pipefail
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
B=$(cd "$1" && pwd); V=$2; C=$B/code
RS=$B/../miniconda3/envs/scrna_r/bin/Rscript; PY=$B/../miniconda3/envs/scanpy/bin/python
mkdir -p "$B/comm"
$RS --vanilla $C/comm_lr.R "$B/comm/cellchatdb.tsv"
cd "$V" && $PY $C/comm_pb.py "$B/.." "$B"
$PY $C/comm_test.py "$B"
