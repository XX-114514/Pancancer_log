#!/usr/bin/env bash
# End-to-end three-layer spatial annotation + QC + multi-scale axis validation for a single Xenium/spatial cohort.
# usage: run_spatial_layered.sh PANEL S0_RUN_DIR H5AD OUT_DIR ENVS_DIR [smoke] [--author-tsv PATH]
# Example:
#   bash run_spatial_layered.sh RCC_Xenium5K "$S0_ROOT" "$PROCESSED_ROOT/S-BIAD4387/S-BIAD4387_RCC_Xenium.raw_spatial.h5ad" "$OUT_DIR" "$ENVS_DIR" smoke
set -euo pipefail
panel=${1:?panel id (e.g. RCC_Xenium5K, MEL_Xenium5K, TNBC_Xenium5K)}
s0=${2:?S0 run directory}
h5ad=${3:?spatial raw h5ad path}
out=${4:?output directory}
env=${5:?conda envs directory}
smoke=${6:-}
shift $(( $# >= 6 ? 6 : $# )) || true
extra_qc_args=("$@")

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="$env/scanpy/bin/python"
mkdir -p "$out/logs"
export TMPDIR="$out/logs" NUMBA_CACHE_DIR="$out/logs/numba" MPLCONFIGDIR="$out/logs/mpl" XDG_CACHE_HOME="$out/logs/cache"
st() { echo "$1 $(date -u +%FT%TZ)" > "$out/STATUS"; }

A10=""
A12="--nperm 10000"
if [[ "$smoke" == "smoke" ]]; then
  A10="--max-cells 50000"
  A12="--nperm 500"
fi

st ANNOTATE_LAYERED
"$PY" "$SCRIPT_DIR/10_annotate_layered.py" --panel "$panel" "$s0" "$h5ad" "$out/annot" \
  --spec "$SCRIPT_DIR/spatial_annotation_specs.json" --threads 8 $A10 \
  > "$out/logs/10_annotate.log" 2>&1

st QC_AND_AGREEMENT
"$PY" "$SCRIPT_DIR/11_qc_and_agreement.py" --panel "$panel" "$h5ad" "$out/annot" "$out/qc" \
  --spec "$SCRIPT_DIR/spatial_annotation_specs.json" ${extra_qc_args[@]+"${extra_qc_args[@]}"} \
  > "$out/logs/11_qc.log" 2>&1

st AXIS_VALIDATION
"$PY" "$SCRIPT_DIR/12_spatial_axis_validation.py" --panel "$panel" "$out/annot" "$out/axis" \
  --spec "$SCRIPT_DIR/spatial_annotation_specs.json" $A12 \
  > "$out/logs/12_axis.log" 2>&1

st DONE
