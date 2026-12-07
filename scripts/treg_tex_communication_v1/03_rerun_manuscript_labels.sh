#!/usr/bin/env bash
# Rerun phase 1 with the manuscript's own curated T states (cells_phaseB_states.tsv.gz from TFINE_ROOT on WEHI).
# Axes, statistics and decision rule stay as frozen in PREREG_axes_v2.md; only the label table changes.
# Usage (on life-bioinfo, in the run directory): bash code/03_rerun_manuscript_labels.sh incoming_manuscript_labels/cells_phaseB_states.tsv.gz
set -euo pipefail
LAB="$1"
PY="${PANCANCER_PYTHON:?set to the python of the scanpy environment}"
T=../20261203_tex_spatial_validation
Z=../20261013_immunotherapy_atlas_v1/outputs/immune_validation_authority_v1.zarr
test -s "$LAB"
sha256sum "$LAB" | tee manuscript_labels.sha256
# header check without head: head closes the pipe early and pipefail then fails on zcat's SIGPIPE (fixed 2026-12-07)
zcat "$LAB" | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="state") f=1} END{exit !f}'
$PY code/01_prep_v3.py "$T/inputs/reference" "$LAB" "$Z" phase1_inputs_manuscript 2>&1 | tee logs/01_prep_manuscript.log
sha256sum phase1_inputs_manuscript/units_PRIVATE.tsv phase1_inputs_manuscript/pseudobulk_PRIVATE.npz > phase1_inputs_manuscript/inputs.sha256
$PY code/02_test.py phase1_inputs_manuscript phase1_results_manuscript discovery 2>&1 | tee logs/02_discovery_manuscript.log
# baseline coupling in the held-out cohorts; axis tests there run only for axes supported in discovery
SUP=$($PY -c "import pandas as pd; r=pd.read_csv('phase1_results_manuscript/results_discovery.tsv',sep='\t'); print(','.join(r[r.supported].test) or 'none')")
$PY code/02_test.py phase1_inputs_manuscript phase1_results_manuscript holdout "$SUP" 2>&1 | tee logs/02_holdout_manuscript.log
