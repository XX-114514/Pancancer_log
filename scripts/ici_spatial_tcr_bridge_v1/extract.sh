#!/bin/bash
# Run from a fresh private directory with RUN_ROOT set.
set -euo pipefail
umask 077
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
t=$RUN_ROOT/20261226_ici_clonal_multisource_post_v1
l4=$RUN_ROOT/20261223_ici_atlas_v2_p0_p2_recheck_v1/ici_atlas_v2_L4_v1/cell_ici_atlas_v2_L4_v1_private.tsv.gz
ln -s "$t/data" data
ln -s "$RUN_ROOT/20261225_ici_atlas_v2_L4_niche_v1/cache" cache
cp "$t/scripts/accept_43.py" .
echo "$RUN_ROOT/20261207_ici_atlas_v2_P2_download/objects/GSE315928.zarr" >zpath
zcat "$l4"|awk -F'\t' 'NR==1||/GSE315928|GSE246613|GSE123813/'|gzip >other.gz
zcat "$l4"|awk -F'\t' 'NR==1||($2~/^GSE(235863|236581|241934|286827)$/ && $13=="CD8_ab")'|cut -f1-7,13,33,36,37|gzip >check.gz
zcat "$l4"|awk -F'\t' 'BEGIN{OFS="\t"} $2~/^GSE(235863|236581|241934|286827)$/ && $4=="tumour"{k=$2 OFS $5 OFS $6 OFS $7 OFS $33 OFS $36 OFS $37;n[k]++;a[k]+=($13=="CD8_ab");b[k]+=($13=="CD4_conv"||$13=="CD4_Treg");c[k]+=($12=="Myeloid")} END{for(k in n)print k,n[k],a[k],b[k],c[k]}' >totals
zcat "$l4" |awk -F'\t' 'BEGIN{OFS="\t"} NR==1||($4=="tumour" && $13=="CD8_ab" && $2~/GSE(123813|235863|236581|246613|286827)/){print $1,$26,$27}'|gzip >scores.gz
