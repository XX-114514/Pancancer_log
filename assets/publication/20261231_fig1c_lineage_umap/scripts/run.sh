#!/bin/bash
# set PANCANCER_ROOT, PANCANCER_DATA1_ROOT and RUN_ROOT first; neighbour pairs (once) -> mapping and palette -> 16 panels, one process each, single-threaded
# ICI_T_NK_matched needs coords/ici_T_NK.tsv.gz first: 01_fit_umap.py ici_T_NK coords
cd "${RUN_ROOT:?}"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=${PYTHON:-python}; P=$($PY 03_plot.py . list)
[ $(ls adj_*.json 2>/dev/null | wc -l) = 15 ] || echo $P | tr ' ' '\n' | grep -v _matched | xargs -P 15 -I{} $PY 03_plot.py . adj {}
$PY 02_build_mapping.py . > logs/mapping.log 2>&1 || exit 1
echo $P | tr ' ' '\n' | xargs -P 15 -I{} $PY 03_plot.py . plot {}
echo DONE
