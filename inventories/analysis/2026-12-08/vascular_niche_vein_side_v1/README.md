# vascular_niche_vein_side_v1

[运行记录](../../../../runs/20261208_vascular_niche_vein_side_v1.md) · [检验计划](../../../../methods/vascular-niche-vein-side-test-plan-v1-20261208.md)

| 文件 | 内容 |
|---|---|
| `cohort_stats.tsv` | 每个 数据集 × 检验 × 静脉定义 × 置换方案 × 子集 × 目标 一行：患者数、倍数、患者方向、置换 p、符号翻转 p |
| `three_class_description.tsv` | 每个单元三类内皮的邻域 T 细胞均值（描述） |
| `qc_counts.tsv` | 每个单元的内皮、T 细胞和各类阳性内皮的细胞数 |
| `params.json` | 参数 |

判定读数：`V_vein_vs_other`、`tile200_x_depth`、`all`、`T50`，TNBC 的 `V_ACKR1` 和肾癌的 `V_selectin`。
