#!/usr/bin/env bash
# 从 GEO 样本目录直连取 Xenium 的矩阵和细胞表（不取图像/转录本/边界）。大小与 filelist.txt 一致才算完成。
E=${PANCANCER_ROOT}/Project_v5/data_expansion_20260909
for G in GSE320142 GSE316387; do
  D=$E/raw/spatial/$G/native; mkdir -p $D; S=https://ftp.ncbi.nlm.nih.gov/geo/series/${G:0:6}nnn/$G
  curl --noproxy '*' -s $S/suppl/filelist.txt > $D/filelist.txt
  curl --noproxy '*' -s $S/soft/${G}_family.soft.gz > $D/${G}_family.soft.gz
  awk -F'\t' '$2~/cell_feature_matrix\.h5$|cells\.parquet\.gz$/{print $2"\t"$4}' $D/filelist.txt | while IFS=$'\t' read f n; do
    gsm=${f%%_*}; u=https://ftp.ncbi.nlm.nih.gov/geo/samples/${gsm:0:7}nnn/$gsm/suppl/$f
    for i in 1 2 3 4 5 6 7 8; do
      [ -f $D/$f ] && [ "$(stat -c %s $D/$f)" -eq "$n" ] && break
      curl --noproxy '*' --fail --silent --connect-timeout 30 --continue-at - --output $D/$f.part $u
      [ -f $D/$f.part ] && [ "$(stat -c %s $D/$f.part)" -eq "$n" ] && mv $D/$f.part $D/$f || sleep 5
    done
    [ -f $D/$f ] && echo "ok $f" || echo "FAILED $f"
  done
done
echo FETCH_DONE
