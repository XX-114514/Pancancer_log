# vascular_niche_tumour_vs_normal_v1

[运行记录](../../../../runs/20261208_vascular_niche_tumour_vs_normal_v1.md) · [检验计划](../../../../methods/vascular-niche-tumour-vs-adjacent-normal-test-plan-v1-20261208.md)

| 文件 | 内容 |
|---|---|
| `cohort_stats.tsv` | 肾癌 Xenium 5K 上肿瘤区对癌旁区的队列层汇总，没有患者行 |
| `R6_cohort.tsv` | 区域内部 ESM1 ≥3 对 ESM1 = 0 内皮旁 T 细胞数的队列层汇总 |

列说明：`rule` 为划区阈值（`main` 是判定规则）；`subset` 为切片范围；`fold` 是患者对数比均值的指数（肿瘤区 / 癌旁区）；`signflip_p` 是对患者做全部符号翻转的精确 p；`gene_null_p` 来自 1,000 个表达匹配的随机基因（集）；`fold_vs_gene_null` 是扣除随机基因平均倍数后的倍数。`readout` 带 `descriptive` 的行不参与判定。
