#!/bin/bash
# L3 chain: assign -> extract -> per group PCA -> Harmony -> Leiden grid; pseudobulk; markers. (ADR-0006)
source <PANCANCER_DATA4>/atlas31_l3_mainstream_20261220/common3.sh
id(){ cat $W/logs/$1.id; }
# assign3.py already ran (job 29057); its output was moved into $W
submit L3_extract none 13 250G graph $W/extract3.py
allg=""
for c in CD4T CD8T NKILC MonoMac DC Gran B Plasma FibMural EC; do
 submit L3_pca_$c $(id L3_extract) 8 160G graph $W/pca3.py $c
 submit L3_hm_$c $(id L3_pca_$c) 12 160G graph $W/embed3.py $c Harmony
 submit L3_g_$c $(id L3_hm_$c) 6 200G graph $W/cluster3.py $c Harmony
 allg="$allg:$(id L3_g_$c)"
done
submit L3_pb "${allg#:}" 13 200G graph $W/pseudobulk3.py
for c in CD4T CD8T NKILC MonoMac DC Gran B Plasma FibMural EC; do
 submit L3_mk_$c $(id L3_pb) 2 96G graph $W/markers3.py $c Harmony
done
