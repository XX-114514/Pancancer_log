# integration_v2 纳入恶性细胞的 CoVarNet：结果表与图

[运行记录](../../../../runs/20261207_integration_v2_tumor_covarnet_v1.md) · [脚本](../../../../scripts/integration_v2_tumor_covarnet_v1/) · [任务日志](../../../../logs/codex/2026/2026-12-08_integration-v2-tumor-covarnet.md) · [空间检验计划](../../../../methods/vascular-niche-spatial-test-plan-v1-20261208.md)

这里只有汇总级结果：没有单元级行、细胞级表或矩阵。结论和边界见运行记录。

## 图（`figures/`，PNG 与 PDF 各一份）

| 文件 | 内容 |
|---|---|
| `fig1_module_weights_K13` | 主设计 13 个模块的节点权重；红色标签为恶性状态节点 |
| `fig2_malignant_TME_pairs` | 恶性状态 × TME 节点，置换 BH<0.05 中最强的 24 对，横线为留一来源范围 |
| `fig3_vascular_niche_vs_infiltration` | a 血管生态位评分与七个浸润指标；b 480 个对照三元组的零分布；c 全部模块评分与浸润 |
| `fig4_niche_vs_TME_nodes` | 生态位评分与其余 41 个 TME 节点；带圈的与生态位成员共用父类 |
| `fig5_endothelial_genesets` | 内皮基因集 × 内皮分层的相关；星号为置换与匹配基因零分布都通过 |
| `fig6_endothelial_MHCII_partial` | 内皮 MHC-II 在逐步加入协变量后的偏相关 |
| `fig7_rank_and_stability` | a 选秩曲线；b 换种子重拟合的模块稳定性 |

## 表（`tables/`）

**模块发现（主设计 `tumor_units`，901 单元 × 69 节点）**

- `W.tsv`：节点 × 模块权重。
- `rank_survey.tsv`：K=2–20 的 cophenetic 与论文规则候选。
- `global_edges.tsv`、`module_edges.tsv`：作者 `cm_network` 的边。
- `module_summary.tsv`：每个模块的前五节点、恶性权重占比、与 R4/K15 的最佳匹配。
- `cosine_vs_R4K15.tsv`：与 R4/K15 各模块的余弦。
- `seed_refit_matches.tsv`：3 组种子重拟合的最佳匹配余弦。
- `malignant_TME_pairs_robustness.tsv`：1,100 对的相关、置换 p、BH、留一来源 / 癌种范围、恶性细胞下限敏感性。
- `summary.json`：运行摘要。
- `all_units_author_zero__*`：敏感性设计（1,196 单元）的同名表。

**血管生态位与浸润（`niche_infiltration/`）**

- `score_node_sets.json`：每个评分用到的节点。
- `score_vs_infiltration.tsv`：评分 × 浸润指标；`unit_filter=parents_ge20` 为主结果。
- `triad_null_all_combinations.tsv`、`triad_null_summary.tsv`：480 个对照三元组。
- `vascular_score_vs_nodes.tsv`：评分与其余 TME 节点。
- `vascular_score_vs_module_scores.tsv`：评分与其他模块评分。

**内皮表达（`endo_expression/`）**

- `gene_sets.json`：预先写定的基因集。
- `endo_geneset_vs_niche.tsv`：基因集 × 分层 × 暴露的相关、置换 p、匹配基因零分布 p。
- `endo_MHCII_partial.tsv`：MHC-II 偏相关（五个协变量模型）。

## 读表时要记住的

- p 值列里只解释置换 p（`perm_p`、`p_perm`）和匹配零分布 p（`gene_null_p_*`、`null_p_*`）。作者 `cm_network` 输出里的 `pval`、`pval_fdr` 是建边用的阈值，不作为关联证据。
- 置换 5,000 次，p 的下限是 0.0002。
- 数据集登记号（GSE 等）出现在 `module_summary.tsv` 的 `top_source` 列，属于公开登记号。
