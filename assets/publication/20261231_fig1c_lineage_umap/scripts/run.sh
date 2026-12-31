#!/bin/bash
# set PANCANCER_ROOT, PANCANCER_DATA1_ROOT and RUN_ROOT first; neighbour pairs (once) -> mapping and palette -> 19 panels, one process each, single-threaded
# *_matched and *_merged need coords/ first: 01_fit_umap.py ici_T_NK|atlas_T_NK|atlas_Myeloid|atlas_B_Plasma coords
cd "${RUN_ROOT:?}"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=${PYTHON:-python}; P=$($PY 03_plot.py . list)
[ $(ls adj_*.json 2>/dev/null | wc -l) = 15 ] || echo $P | tr ' ' '\n' | grep -vE '_(matched|merged)$' | xargs -P 15 -I{} $PY 03_plot.py . adj {}
$PY 02_build_mapping.py . > logs/mapping.log 2>&1 || exit 1
echo $P | tr ' ' '\n' | xargs -P 15 -I{} $PY 03_plot.py . plot {}
echo DONE
