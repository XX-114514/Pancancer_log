#!/usr/bin/env bash
# Phase 2 of config-driven lineage fine annotation (after manual review & writing LABEL_DIR/cluster_labels.tsv):
#   [optional 63 subcluster] -> 64 apply_labels -> 65 stability (resolution + alt_harmony) -> 66 unit continuous programs.
# usage: run_lineage_finalize.sh LINEAGE RUN_DIR ENVS_DIR OUT_SUBDIR LABEL_DIR [KEY] [PARENTS_CSV]
# Example (no SUB):   bash scripts/run_lineage_finalize.sh myeloid "$RUN_ROOT" "$ENVS_DIR" v4_myeloid scripts/myeloid_labels_v1 leiden_r2.5
# Example (with SUB): bash scripts/run_lineage_finalize.sh myeloid "$RUN_ROOT" "$ENVS_DIR" v4_myeloid scripts/myeloid_labels_v1 leiden_r2.5 2,7
set -euo pipefail
lin=${1:?lineage}
run=${2:?run dir}
env=${3:?envs dir}
o=${4:?output subdir}
lab=${5:?label dir containing cluster_labels.tsv}
key=${6:-leiden_r2.5}
parents=${7:-}

cd "$run"
mkdir -p logs
export TMPDIR="$run/logs" NUMBA_CACHE_DIR="$run/logs/numba" MPLCONFIGDIR="$run/logs/mpl" XDG_CACHE_HOME="$run/logs/cache"
SPEC=scripts/lineage_specs.json
tag=$(basename "$o")
st() { echo "$1 $(date -u +%FT%TZ)" > "$o/FINALIZE_STATUS"; }

sub_arg=""
if [[ -n "$parents" ]]; then
  st SUBCLUSTER
  "$env/scanpy/bin/python" scripts/63_lineage_subcluster.py --lineage "$lin" --spec "$SPEC" \
    "$o/assemble/counts_${lin}.h5ad" "$o/scvi" "$o/clusters" "$o/subclusters" \
    --parents "$parents" --key "$key" > "logs/63_${tag}.log" 2>&1
  sub_arg="--subclusters $o/subclusters"
  if [[ ! -f "$lab/sub_labels.tsv" ]]; then
    st READY_FOR_SUB_LABELS
    echo "Subcluster review written to $o/subclusters/subcluster_review.tsv; add $lab/sub_labels.tsv and re-run."
    exit 0
  fi
fi

st APPLY_LABELS
"$env/scanpy/bin/python" scripts/64_lineage_apply_labels.py --lineage "$lin" --spec "$SPEC" \
  "$o/assemble/counts_${lin}.h5ad" "$o/clusters" "$lab" "$o/labels_v1" \
  --key "$key" $sub_arg > "logs/64_${tag}.log" 2>&1

st STABILITY
alt_arg=""
[[ -d "$o/clusters_alt_harmony" ]] && alt_arg="--alt-clusters $o/clusters_alt_harmony"
"$env/scanpy/bin/python" scripts/65_lineage_stability.py --lineage "$lin" \
  "$o/clusters" "$o/labels_v1" "$o/stability_v1" --key "$key" $alt_arg \
  > "logs/65_${tag}.log" 2>&1

st UNIT_PROGRAMS
"$env/scanpy/bin/python" scripts/66_lineage_unit_programs.py --lineage "$lin" --spec "$SPEC" \
  v2_candidate v2_candidate/cell_scope_private.tsv.gz v3_annotation/consensus/cell_broad_consensus_private.tsv.gz \
  "$o/programs_v1" --fine-labels "$o/labels_v1/cell_${lin}_fine_private.tsv.gz" \
  > "logs/66_${tag}.log" 2>&1

st FINALIZE_DONE
