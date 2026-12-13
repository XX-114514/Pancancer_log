#!/bin/bash
# Source-balanced refit (pre-registered 2026-12-14): cap every source at 45 units, 50 draws, nsNMF at K=4 and K=8,
# project all units back onto each draw's W, then rerun the pre-registered paired and response tests.
# usage: run_balanced.sh RUN ENVROOT CLINICAL_MANIFEST [CAP] [DRAWS]
set -u; cd "$1"; env=$2; L=$3; cap=${4:-45}; draws=${5:-50}
P=covarnet_balanced; S=covarnet_relabel; py=$env/scanpy/bin/python; R=$env/scrna_r/bin/Rscript; F=scripts/covarnet_copied
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLCONFIGDIR=$1/logs/mpl
st() { echo "$1" >> $P/STATUS; }; mkdir -p $P/logs; echo START > $P/STATUS

$py scripts/26_balanced_draws.py $S/fit_author_zero/frequency.tsv $S/frequency/unit_metadata.tsv $P/draws \
  --cap "$cap" --draws "$draws" > logs/balanced_draws.log 2>&1 || { st DRAWS_FAILED; exit 1; }
st DRAWS_DONE

# one nsNMF fit per draw and K, 19 at a time
for k in 4 8; do
  mkdir -p "$P/K0$k"
  seq -f %03g 1 "$draws" | xargs -P 19 -I@ bash -c \
    "$R --vanilla scripts/26_balanced_fit.R $P/draws/scaled_all_units.tsv $P/draws/units_draw@.txt $k \
       $P/K0$k/W_draw@.tsv \$((20261214 + 10#@)) > $P/logs/fit_K0$k-draw@.out 2>&1"
  st FITS_K0${k}_DONE
done

# projection onto all units, then the same tests as the earlier rounds
for k in 4 8; do
  for w in "$P/K0$k"/W_draw*.tsv; do
    [[ -s $w ]] || { st MISSING_$(basename "$w"); continue; }
    d=$P/K0$k/draw$(basename "$w" .tsv | sed 's/W_draw//'); mkdir -p "$d"
    $py scripts/27_balanced_project.py $P/draws/scaled_all_units.tsv "$w" $S/fit_author_zero/export_K0$k/W.tsv \
      "$d/H.tsv" "$d/match.tsv" > "$d/project.log" 2>&1 || { st PROJECT_$(basename "$d")_FAILED; continue; }
    $py scripts/13_pilot_paired_test.py "$d/H.tsv" $S/frequency/unit_metadata.tsv "$d/paired" > "$d/paired.log" 2>&1 || st PAIRED_$(basename "$d")_FAILED
    $py scripts/15_pilot_response.py "$d/H.tsv" $S/frequency/unit_metadata.tsv "$L" "$d/response" > "$d/response.log" 2>&1 || st RESPONSE_$(basename "$d")_FAILED
  done
  st TESTS_K0${k}_DONE
  $py scripts/28_balanced_summary.py $P "0$k" $P/balanced_K0$k > logs/balanced_summary_K0$k.log 2>&1 || st SUMMARY_K0${k}_FAILED
done

# secondary: does the paper rule still pick K=4 on a balanced draw? Raw frequencies, the standard pipeline's own scaling.
d=$P/rank_draw001; mkdir -p "$d"
$py - "$S/fit_author_zero/frequency.tsv" "$P/draws/units_draw001.txt" "$d/frequency.tsv" <<'PY' > logs/balanced_rank_input.log 2>&1 || { st RANK_INPUT_FAILED; exit 1; }
import sys, pandas as pd
F = pd.read_csv(sys.argv[1], sep="\t", index_col=0)
keep = {l.strip() for l in open(sys.argv[2]) if l.strip()}
cols = ["majorCluster"] + [c for c in F.columns if c.replace("unit:", "", 1) in keep]
F[cols].to_csv(sys.argv[3], sep="\t"); print(len(cols) - 1, "units")
PY
bash $F/run_ranks.sh "$d" > logs/balanced_ranks.log 2>&1 || { st RANKS_FAILED; exit 1; }
$R --vanilla $F/export.R "$d/rank" "$d/frequency.tsv" $F/frozen_author_CoVarNet_v1.R "$d/export" > logs/balanced_rank_export.log 2>&1 || st RANK_EXPORT_FAILED
st ALL_DONE
