#!/usr/bin/env bash
cd "$(dirname "$0")"; PY=${SERVER_ROOT}/miniconda3/envs/spatial/bin/python
for s in a1_GSE273952 a6_GSE326101 a2_GSE310352 a4_Xenium_10x a5_GSE280315 a3_NSCLC_CosMx; do
  echo "===== $s $(date +%T)"; $PY $s.py 2>&1 | tail -40; echo "===== end $s exit=${PIPESTATUS[0]}"
done
echo ALL_ASSEMBLY_FINISHED
