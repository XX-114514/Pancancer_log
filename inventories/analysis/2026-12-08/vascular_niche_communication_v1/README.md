# vascular_niche_communication_v1

[运行记录](../../../../runs/20261208_vascular_niche_communication_v1.md) · [检验计划](../../../../methods/vascular-niche-communication-test-plan-v1-20261208.md)

| 文件 | 内容 |
|---|---|
| `comm_step1_endothelial.tsv` | 第 1 步全部统计：`test_type=T1_paired` 为同一单元内内皮亚型间的集合得分差，`T2_within_subtype` 为亚型内与 ESM1 内皮占比的相关。只有队列层汇总，没有单元行 |
| `gene_sets.json` | 预设基因集 |

列说明：`mean_diff_z` 是集合 z 得分差对单元的均值；`share_units_negative` 是差值为负的单元比例；`perm_p` 是置换 p（5,000 次，下限 0.0002）；`gene_null_p_two_sided` 是相对 2,000 个表达匹配随机基因集的 p（下限 0.0005）；`gene_null_mean` 是随机基因集的均值，不为 0。判定读数是 `contrast=tip_minus_venous` 下的 `A_all` 和 `B_all`。`set` 以 `gene:` 开头的行是单基因，只作描述。
