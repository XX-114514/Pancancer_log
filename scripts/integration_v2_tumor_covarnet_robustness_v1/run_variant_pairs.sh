#!/usr/bin/env bash
# usage: run_variant_pairs.sh <variants_dir> <out_root>  ; family-wise pair tests for the main alternative node definitions
set -euo pipefail
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2
here=$(cd "$(dirname "$0")" && pwd)
for v in gavish24 gavish24_f5 gavscore24_srcz posfrac24 all41_srcz nocc21_srcz; do
  nice -n 10 "${PYTHON:-python}" "$here/pairs_maxT.py" "$1/$v/frequency.tsv" "$1/$v/unit_metadata.tsv" "$2/$v" 5000 50000 > "$2/$v.log" 2>&1
done
echo PAIRS_DONE
