# Annotation 1｜B/Plasma 深度与恶性判定分歧

2026-12-17，life-bioinfo 迁移快照，Slurm 26721 COMPLETED。运行 [脚本](../scripts/qc_four_v1/overlap.py) 时以 from_WEHI_20261107 为当前目录。输出 annotation1_overlap_20261217/{source,sample_id}.tsv 仅留服务器。R2 label_major=B_Plasma 全集按唯一 cell_id 对齐 TME Zarr obs，包含后续移除或转谱系的细胞。低深度取 R1 keep_flag_low_depth，分歧限定 uncertain 且 normal 与 cnv_positive。其余包含其他分歧和参考细胞。

|R1|目标分歧|其余|目标分歧占比|
|---|---:|---:|---:|
|低深度|10963|92892|10.56%|
|其余|19117|190280|9.13%|

目标分歧中 36.45% 低深度。粗 OR 1.175。每层独立期望为低深度数乘目标分歧数除以层大小。按 68 个来源求和期望 9495.86，Mantel–Haenszel OR 1.379。按来源和 sample_id 联合分层，共 1101 层，期望 9979.69，OR 1.600。仅 283 层两变量均变化，其中 200 层正关联。按样本表排除目标分歧最多的 GSE184362（7275 个，交集 2072）后 OR 1.599。样本内超额约 982 个。分层 OR 为交叉乘积分别除以层大小后求和之比。

描述性结果，未校正患者内相关性、亚型、癌种或参考选择。R1 标记来自簇，不能推断单细胞 UMI 的因果作用或判定假阳性。下一步优先对 GSE184362 和来源内反向的 GSE131907（284 对期望 514.70）做亚型、参考和连续 CNV 分数审计。
