#!/bin/bash
# After the rank survey: network, seeds, leave-one-source-out, refitted null, gates. usage: post.sh BASE DESIGN
set -euo pipefail
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
B=$1; D=$B/$2; C=$B/code; P=${SLURM_CPUS_PER_TASK:-4}
RS=$B/../miniconda3/envs/scrna_r/bin/Rscript; PY=$B/../miniconda3/envs/scanpy/bin/python
$RS --vanilla $C/assemble.R $D $C/author_CoVarNet_e59b314.R $D/assemble 20261221
if grep -q NO_ADMISSIBLE_RANK $D/assemble/complete.json; then echo "NO MODULE: $2"; exit 0; fi
K=$($PY -c "import json;print(json.load(open('$D/assemble/complete.json'))['selected_rank'])"); echo "K=$K"
COVARNET_CORR=0.5 $RS --vanilla $C/assemble.R $D $C/author_CoVarNet_e59b314.R $D/assemble_corr05 20261221 $K
$RS --vanilla $C/refit.R $D/frequency.tsv $D/assemble/W.tsv $D/assemble
N=$($PY -c "import pandas as pd;print(pd.read_csv('$D/unit_meta.tsv',sep='\t').source.nunique())")
seq 1 $N | xargs -P $P -I{} $RS --vanilla $C/loso.R $D $K $D/loso {} > $D/loso.log 2>&1
$RS --vanilla $C/null.R $D $K 0 0
seq 1 200 | xargs -P $P -I{} $RS --vanilla $C/null.R $D $K {} {} > $D/null.log 2>&1
$PY $C/gate.py $D
