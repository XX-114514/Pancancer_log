#!/usr/bin/env bash
# usage: run_variant_fits.sh <variants_dir> <author.R> <out_root> <parallel>
# K=13 for every variant (same NMF seed as the selected model); K=2..20 for the variants listed in SURVEY.
set -uo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
here=$(cd "$(dirname "$0")" && pwd); R=${RSCRIPT:-Rscript}; V=$1; A=$2; O=$3
SURVEY="all41_srcz gavish24 posfrac24"
mkdir -p "$O/_logs"
{ for d in "$V"/*/; do v=$(basename "$d"); echo "$v 13"; done
  for v in $SURVEY; do for k in $(seq 2 20); do [ "$k" = 13 ] || echo "$v $k"; done; done; } |
xargs -P "$4" -L 1 sh -c 'v=$0; k=$1; nice -n 10 '"$R"' --vanilla '"$here"'/fit_one.R '"$V"'/$v/frequency.tsv '"$V"'/$v/unit_metadata.tsv '"$A"' '"$O"'/$v $k plain $(printf K%02d $k) 0 $((20261207+k)) > '"$O"'/_logs/$v-$k.out 2>&1'
echo VARIANT_FITS_DONE
