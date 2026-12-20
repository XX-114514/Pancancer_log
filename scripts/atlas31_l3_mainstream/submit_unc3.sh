#!/bin/bash
source <PANCANCER_DATA4>/atlas31_l3_mainstream_20261220/common3.sh
for c in CD4T CD8T NKILC; do submit L3_unc3_$c none 4 120G graph $W/uncertainty3.py $c; done
