# vascular_niche_mhc2_insitu_v1

[运行记录](../../../../runs/20261208_vascular_niche_mhc2_insitu_v1.md) · [检验计划](../../../../methods/vascular-niche-mhc2-insitu-test-plan-v1-20261208.md)

| 文件 | 内容 |
|---|---|
| `cohort_stats.tsv` | 肺癌 MERFISH 上内皮 MHC-II 原位检验的队列层汇总，没有患者行 |

列说明：`contrast` 为对比（`nontip_near50_far100_ge2` 是判定对比；`own_ESM1_ge2_vs_0` 只作描述）；`scheme` 为置换分层（S1 是判定分层）；`fold` 是集合转录本占比之比，已除以置换期望；`patients_positive / negative` 是患者方向；`perm_p` 下限 0.001；`gene_null_p` 来自 1,000 个表达匹配的随机基因集；`top_gene_share` 是集合内最高基因占集合转录本的比例。`set` 以 `gene:` 开头的行是单基因，只作描述。
