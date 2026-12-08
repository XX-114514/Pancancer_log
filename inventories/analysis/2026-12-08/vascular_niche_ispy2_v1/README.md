# vascular_niche_ispy2_v1

[运行记录](../../../../runs/20261208_vascular_niche_ispy2_v1.md) · [检验计划](../../../../methods/vascular-niche-ispy2-pcr-test-plan-v1-20261208.md)

| 文件 | 内容 |
|---|---|
| `pcr_results.tsv` | 每个比较 × 读数一行：两臂的分层得分 z、每 1 个标准差的 OR、交互统计量 D、置换 p、匹配基因 p、按中位数二分的 pCR 计数。汇总层，没有患者行 |
| `tcell_results.tsv` | ESM1 读数与 CD8 T 得分的相关 |
| `synthetic_check.tsv` | 合成数据检验：假阳性率与功效 |
| `params.json` | 人数、基因集、匹配规则、各分析集的 ESM1 与泛内皮得分相关 |

判定读数是两个标 `(primary)` 的比较里 `ESM1_resid_panEC (primary)` 的 `perm_p_interaction` 和 `gene_null_p_interaction`。`perm_p` 为 0 的格子实际是下限（pCR 检验 0.0002，T 细胞相关 0.0005）。
