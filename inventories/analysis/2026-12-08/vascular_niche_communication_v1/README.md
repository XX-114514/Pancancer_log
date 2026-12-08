# vascular_niche_communication_v1

[运行记录](../../../../runs/20261208_vascular_niche_communication_v1.md) · [检验计划](../../../../methods/vascular-niche-communication-test-plan-v1-20261208.md)

| 文件 | 内容 |
|---|---|
| `comm_step1_endothelial.tsv` | 第 1 步全部统计：`test_type=T1_paired` 为同一单元内内皮亚型间的集合得分差，`T2_within_subtype` 为亚型内与 ESM1 内皮占比的相关。只有队列层汇总，没有单元行 |
| `gene_sets.json` | 预设基因集 |
| `comm_step2_spatial_rcc.tsv` | 第 2 步，肾癌 Xenium：`kind=S1` 为内皮自身表达，`S2` 为内皮旁 T 细胞；队列层汇总 |
| `comm_step2_spatial_tnbc.tsv` | 第 2 步，乳腺 Xenium（纳入门槛各 ≥ 30） |

列说明：`mean_diff_z` 是集合 z 得分差对单元的均值；`share_units_negative` 是差值为负的单元比例；`perm_p` 是置换 p（5,000 次，下限 0.0002）；`gene_null_p_two_sided` 是相对 2,000 个表达匹配随机基因集的 p（下限 0.0005）；`gene_null_mean` 是随机基因集的均值，不为 0。判定读数是 `contrast=tip_minus_venous` 下的 `A_all` 和 `B_all`。`set` 以 `gene:` 开头的行是单基因，只作描述。

第 2 步的列：`fold` 是集合转录本占比之比（ESM1⁺ 对 ESM1⁻），已除以置换期望；`patient_median_fold` 是患者中位数；`perm_p` 下限 0.001；`gene_null_p_two_sided` 来自 1,000 个表达匹配的随机基因集。判定读数是 `contrast=ESM1_ge3_vs_0` 下的 `EC_adhesion` 和 `T_exhaustion`。`n_genes=0` 的行表示基因不在面板上。
