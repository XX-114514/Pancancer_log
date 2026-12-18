# Annotation 1｜双细胞与恶性判定联合复核

在迁移快照根目录运行。将三个脚本置于同一新建受控输出目录，先执行 joint.py，成功后执行 reference.py 和 report_joint.py。使用 scanpy Python 环境。原对象及标签只读。输出每来源一张 cell_id 索引表。R4 范围以 is_node=True 为准。所有数据均为既有调用的复核。

## 使用口径

- doublet=dual 表示 R1 remove_doublet_like 与 TME Scrublet 阳性重叠。cluster 是其余 R1 双细胞样簇，scrub_review 为其余 Scrublet 阳性。no_flag 可能未评分，须同时读 scrub。outside 表示无对应行，unknown 表示有行但证据不全。R1 可能使用过 Scrublet，两者不独立。
- supported_malignant 限原恶性、scATOMIC tumour 且细胞 CNV 越阈。历史恶性均要求簇阳性，CNV 主导癌种也保留原判。其余原恶性进入 malignant_review。该分层没有全队列双细胞排除保证。
- cell_cnv 沿用原分数或相关性超过控制第 99 百分位的规则，要求两项数值及阈值完整。参考谱系不作为候选。negative_cluster_cell_positive 仅供复核。未分类、参考谱系和未评价须读原始 scATOMIC_tumour、cnv_call，不能把 unchanged 当作双阴性。
- strict_tme 为 R4 节点中原 non_malignant、Scrublet 明确阴性且无 R1 双细胞样标记的敏感性子集。不是逐细胞 CNV 阴性集。不得据此覆盖正式注释或直接更改模块。

## 结果

72 来源共 4,720,931 行。A0 Scrublet 覆盖含恶性的全单位，12,331 阳性，11,027 未确定。R1 五大池 2,809,538 个细胞，102,770 位于双细胞样簇，其中 2,263 同时阳性、100,225 阴性、282 未确定。簇外另有 5,194 阳性。不得仅据交集小就恢复被移除的簇。A0 设计用途为簇证据。

原恶性 1,214,740，三项支持 1,097,675，其中 Scrublet 阴性 1,092,198，阳性 1,213，未知 4,264。建议仅用阴性部分作保守参考候选。余下 117,065 原恶性单独审阅。全队列候选中 scATOMIC tumour 与簇 CNV 双阳 1,142,955，双阴 498,440，normal/阳 322,967，tumour/阴 116,403，未运行/阳 107。CNV 主导癌种使分歧数不同于 uncertain 数。

B/Plasma 30,080 个目标分歧中，24,241 个细胞自身越阈，5,839 个未越阈。Scrublet 阳性 140，R1 双细胞样簇 651，重叠 20，两者均未标记 29,309（含 1 个未知）。低深度交集 10,963 中 9,013 自身越阈。GSE184362 为 5,923/7,275，GSE131907 为 1,175/1,648。

R4 节点 2,457,049。严格分支保留 2,401,414，排除 uncertain 45,909、其余 Scrublet 阳性 4,154、其余未知 5,572。Plasma 19,217/92,329 uncertain，B 为 5,572/179,654。Stromal 209,515 中 normal/簇阳 1,124（细胞阳 681），tumour/簇阴 187（细胞阳 68），另有 normal/簇阴但细胞阳 1,415。建议优先复核上述 681 和 68，避免直接将 EMT 或混合表达当成恶性。

[汇总表](../inventories/qc_four_v1/joint/) 仅包含非个体统计。

## 借用参考与重点节点

reference.py 完成后运行 compare_reference.py。1,258 单位严格匹配。仅对 scATOMIC normal/tumour 且 CNV 簇可判定者比较分歧。181 借用单位为 75,942/318,598（23.84%），1,077 自有单位为 363,428/1,762,167（20.62%）。限定两组都有可判定细胞的 41 来源，每来源等权，借用组 22.04%，自有组 25.70%，仅 15 来源借用组更高。比较的群体和权重均发生变化，不能推断借用的因果影响。B/Plasma 目标分歧仅 410/30,080 来自借用单位。下一步需在同一批候选细胞上替换参考。

R4 节点 uncertain 集中于 Str_Pericyte_RGS5 497/64,248，Str_CAF-inflam_CXCL8 327/16,081，Str_CAF-matrix_COL11A1 208/51,636。建议检查其来源、跨谱系表达及连续 CNA 谱。结果不能验证 EMT、双细胞或恶性真值。
