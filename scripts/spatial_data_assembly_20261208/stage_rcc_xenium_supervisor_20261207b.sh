#!/usr/bin/env bash
# S-BIAD4387 续传（第二版）。与第一版的区别：
#   1. 不用 curl --retry：服务器上的 curl 7.29 在重试时会把 .part 清零，已下的部分白费；
#   2. 每个文件自己循环续传，直到大小与官方清单一致才改名；
#   3. 6 路并发（EBI 对本机大约只放 6 条连接）。
# 只写 inputs/S-BIAD4387 和 logs，最长运行 30 小时。
T=${PANCANCER_ROOT}/Project_v5/runs/20261203_tex_spatial_validation
IN=$T/inputs/S-BIAD4387
L=$T/logs/stage_rcc_xenium_resume_20261207.log
TASKS=$T/logs/stage_rcc_xenium_tasks_20261208.tsv
END=$(( $(date +%s) + 30*3600 ))
export IN L END

python3 - "$T/code/S-BIAD4387_samples.tsv" > "$TASKS" <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
out = []
for r in rows:
    for f, name in (('matrix', 'cell_feature_matrix.h5'), ('centroid', 'cells.parquet')):
        url = r[f + '_url']
        assert url.startswith('https://ftp.ebi.ac.uk/') and '/S-BIAD4387/Files/' in url
        out.append((int(r[f + '_bytes']), r['bundle'], name, url))
for b, bundle, name, url in sorted(out):
    print(bundle, name, b, url, sep='\t')
PY

fetch_one() {
  local bundle=$1 name=$2 bytes=$3 url=$4
  local out=$IN/$bundle/$name part=$IN/$bundle/$name.part
  mkdir -p "$IN/$bundle"
  [ -f "$out" ] && [ "$(stat -c %s "$out")" -eq "$bytes" ] && return 0
  while [ "$(date +%s)" -lt "$END" ]; do
    local have=0; [ -f "$part" ] && have=$(stat -c %s "$part")
    if [ "$have" -gt "$bytes" ]; then rm -f "$part"; have=0; fi
    if [ "$have" -eq "$bytes" ]; then mv "$part" "$out"; echo "[v2 $(date +%F_%T)] done $bundle/$name" >> "$L"; return 0; fi
    curl --noproxy '*' --fail --silent --connect-timeout 20 --max-time 1800 \
         --speed-limit 500 --speed-time 90 --continue-at - --output "$part" "$url"
    sleep $(( 5 + RANDOM % 20 ))
  done
  return 1
}
export -f fetch_one

echo "[supervisor v2 $(date +%F_%T)] start, $(wc -l < "$TASKS") files in manifest" >> "$L"
tr '\t' '\n' < "$TASKS" | xargs -d '\n' -n 4 -P 6 bash -c 'fetch_one "$@"' _
m=$(find "$IN" -name cell_feature_matrix.h5 | wc -l); c=$(find "$IN" -name cells.parquet | wc -l)
echo "[supervisor v2 $(date +%F_%T)] matrices=$m centroids=$c" >> "$L"
if [ "$m" -eq 42 ] && [ "$c" -eq 42 ]; then echo "[supervisor] ALL42_COMPLETE" >> "$L"; else echo "[supervisor] stopped after 30 rounds (v2 deadline)" >> "$L"; fi
