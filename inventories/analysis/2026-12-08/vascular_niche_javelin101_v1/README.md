# vascular_niche_javelin101_v1

[运行记录](../../../../runs/20261208_vascular_niche_javelin101_v1.md) · [检验计划](../../../../methods/vascular-niche-javelin101-pfs-test-plan-v1-20261208.md)

| 文件 | 内容 |
|---|---|
| `pfs_results.tsv` | 每个读数一行：两臂的 Cox 得分 z、每 1 个标准差的 HR、Δz、置换 p、匹配基因 p、按中位数二分的 KM 中位 PFS。队列层汇总，没有患者行 |
| `tcell_results.tsv` | ESM1 读数与 CD8 T 得分的相关 |
| `params.json` | 人数、事件数、基因集、匹配规则 |

判定读数是 `ESM1_resid_panEC (primary)` 的 `perm_p_interaction` 和 `gene_null_p_interaction`。`perm_p` 为 0 的格子实际是下限 0.0002。
