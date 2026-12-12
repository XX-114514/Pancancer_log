#!/usr/bin/env bash
# T/NK fine-annotation chain: 40 assemble -> (41 scVI on GPU || 32 R4 CellTypist on T/NK cells) -> 42 clustering + review tables.
# usage: run_v4_tnk.sh RUN_DIR ENVS_DIR OUT_SUBDIR [smoke]
set -uo pipefail
run=$1; env=$2; o=$3; smoke=${4:-}; cd "$run"; mkdir -p "$o" logs
export TMPDIR="$run/logs" NUMBA_CACHE_DIR="$run/logs/numba" MPLCONFIGDIR="$run/logs/mpl" XDG_CACHE_HOME="$run/logs/cache"
R4=covarnet_pilot/r4_transfer/r4_celltypist.pkl
if [[ -n "$smoke" ]]; then A40="--max-per-pointer 3000 --hvg-cells 3000"; A41="--epochs 2"; W=4; A42="--sub 30000 --res 1.0,2.0 --threads 16"
else A40=""; A41="--epochs 30"; W=12; A42="--sub 500000 --res 1.0,2.0,3.0 --threads 32"; fi
st() { echo "$1" > "$o/STATUS"; }
st ASSEMBLE
"$env/scanpy/bin/python" scripts/40_tnk_assemble.py v2_candidate v2_candidate/cell_scope_private.tsv.gz v3_annotation/consensus/cell_broad_consensus_private.tsv.gz "$o/assemble" $A40 > "logs/40_$(basename $o).log" 2>&1 || { st ASSEMBLE_FAILED; exit 1; }
"$env/scanpy/bin/python" -c "import anndata as ad,sys; ad.read_h5ad(sys.argv[1],backed='r').obs_names.to_series().to_csv(sys.argv[2],index=False,header=False)" "$o/assemble/counts_tnk.h5ad" "$o/assemble/cell_ids_private.txt.gz"
st SCVI_AND_R4
"$env/scvi/bin/python" scripts/41_tnk_scvi.py "$o/assemble/counts_tnk.h5ad" "$o/scvi" $A41 > "logs/41_$(basename $o).log" 2>&1 & p41=$!
"$env/scanpy/bin/python" scripts/32_celltypist_reference.py v2_candidate v2_candidate/cell_scope_private.tsv.gz "$o/r4" --models "$R4" --workers $W --keep-ids "$o/assemble/cell_ids_private.txt.gz" > "logs/32r4_$(basename $o).log" 2>&1 & p32=$!
wait $p41; e41=$?; wait $p32; e32=$?
[[ $e41 -eq 0 ]] || { st "SCVI_FAILED exit=$e41"; exit 1; }
r4arg="--r4 $o/r4/calls_private"; [[ $e32 -eq 0 ]] || { r4arg=""; echo "R4 failed exit=$e32; clustering without R4" >> "$o/STATUS.note"; }
st CLUSTER
"$env/scanpy/bin/python" scripts/42_tnk_cluster_review.py "$o/assemble/counts_tnk.h5ad" "$o/scvi" "$o/clusters" $r4arg $A42 > "logs/42_$(basename $o).log" 2>&1
st "DONE exit=$?"
