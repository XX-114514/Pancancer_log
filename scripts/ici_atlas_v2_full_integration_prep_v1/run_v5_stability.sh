#!/usr/bin/env bash
# T/NK stability checks the annotation plan left open: label overlap across resolutions, then the same test
# against a scVI latent trained to convergence. Writes under $OUT (default v4_tnk).
# usage: run_v5_stability.sh RUN_DIR ENVS_DIR [OUT_SUBDIR] [EPOCHS] [THREADS]
set -euo pipefail
R="${1:?run dir}"; env="${2:?envs dir}"; o="${3:-v4_tnk}"; ep="${4:-200}"; W="${5:-16}"
cd "$R"
export OMP_NUM_THREADS=$W OPENBLAS_NUM_THREADS=$W MKL_NUM_THREADS=$W NUMBA_NUM_THREADS=$W
st(){ echo "$1 $(date -u +%FT%TZ)" >> "$o/STABILITY_STATUS"; }
mkdir -p "$o"; st START

# (1) resolution check on the existing latent -- cheap, no GPU
"$env/scanpy/bin/python" scripts/45_tnk_stability.py "$o/clusters" "$o/labels_v1" "$o/stability_v1" \
  > "logs/45_res_$(basename $o).log" 2>&1 || { st RESOLUTION_FAILED; exit 1; }
st RESOLUTION_DONE

# (2) scVI to convergence (early stopping on validation ELBO), then r3 clustering on the new latent
"$env/scvi/bin/python" scripts/41_tnk_scvi.py "$o/assemble/counts_tnk.h5ad" "$o/scvi_conv" --epochs "$ep" \
  > "logs/41_conv_$(basename $o).log" 2>&1 || { st SCVI_CONV_FAILED; exit 1; }
st SCVI_CONV_DONE
"$env/scanpy/bin/python" scripts/42_tnk_cluster_review.py "$o/assemble/counts_tnk.h5ad" "$o/scvi_conv" "$o/clusters_conv" \
  --res 3.0 --threads "$W" --no-stability > "logs/42_conv_$(basename $o).log" 2>&1 || { st CLUSTER_CONV_FAILED; exit 1; }
st CLUSTER_CONV_DONE

# (3) both checks together
"$env/scanpy/bin/python" scripts/45_tnk_stability.py "$o/clusters" "$o/labels_v1" "$o/stability_v2" \
  --alt-clusters "$o/clusters_conv" > "logs/45_full_$(basename $o).log" 2>&1 || { st FULL_FAILED; exit 1; }
st ALL_DONE
