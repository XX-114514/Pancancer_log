#!/usr/bin/env bash
# Writes the refit task list (one line = arguments of fit_one.R after the three fixed inputs and out_root).
# usage: make_tasks.sh frequency.tsv > tasks.txt
set -euo pipefail
f=$1
echo "13 plain plain_K13_baseline_seed 0 20261220"
for b in $(seq 1 200); do printf "13 permblock permblock/b%04d %d %d\n" $b $((1000+b)) $((5000+b)); done
for b in $(seq 1 100); do printf "13 permall permall/b%04d %d %d\n" $b $((2000+b)) $((6000+b)); done
for b in $(seq 1 50);  do printf "13 unitmask unitmask/b%04d %d %d\n" $b $((3000+b)) $((7000+b)); done
for k in 12 13 14 15; do echo "$k dropmal dropmal/K$k 0 $((20261207+k))"; done
cut -f1 "$f" | tail -n +2 | while read n; do echo "13 dropnode:$n dropnode/$n 0 20261220"; done
