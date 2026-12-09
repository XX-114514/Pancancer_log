#!/bin/bash
# Download matrix + spatial files for the recommended GEO Visium series. Stops if group usage exceeds the guard.
cd "$(dirname "$0")"
unset http_proxy https_proxy HTTP_PROXY HTTPS_PROXY all_proxy ALL_PROXY
GUARD_KB=$((1990*1024*1024))
for a in $(cat series_order.txt); do
  used=$(quota -g 2>/dev/null | tail -1 | awk '{gsub(/\*/,"",$1); print $1}')
  if [ -z "$used" ] || [ "$used" -gt "$GUARD_KB" ]; then echo "$(date +%F_%T) STOP guard: used_kb=$used before $a"; exit 3; fi
  mkdir -p data/$a
  echo "$(date +%F_%T) START $a used_kb=$used"
  aria2c -i aria/$a.txt -d data/$a -j 6 -x 8 -s 8 -k 2M --lowest-speed-limit=150K -c --auto-file-renaming=false --allow-overwrite=true --max-tries=0 --retry-wait=3 --timeout=60 --connect-timeout=30 --console-log-level=warn --summary-interval=0 > logs/$a.aria.log 2>&1
  echo "$(date +%F_%T) END $a rc=$? n=$(ls data/$a | wc -l) size=$(du -sm data/$a | cut -f1)M"
done
echo "$(date +%F_%T) ALL_DONE"
