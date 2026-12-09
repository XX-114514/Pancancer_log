# T4 含恶性细胞 CoVarNet 的稳健性检验：结果表与图

[运行记录](../../../../runs/20261209_integration_v2_tumor_covarnet_robustness_v1.md) · [脚本](../../../../scripts/integration_v2_tumor_covarnet_robustness_v1/) · [任务日志](../../../../logs/codex/2026/2026-12-09_t4-covarnet-robustness.md)

这里只放汇总级结果，没有单元级行、细胞级表或矩阵。结论和边界见运行记录。

## 图（`figures/`，PNG 与 PDF 各一份）

| 文件 | 内容 |
|---|---|
| `fig1_node_permutation` | 块置换零分布：混合指数、最恶性模块的占比、恶性–TME 边；全节点置换零分布：cophenetic |
| `fig2_module_stability` | 13 个模块在单元遮蔽、换种子、逐节点去除下的最佳余弦，灰柱为全节点置换零分布的 95% 分位 |
| `fig3_prespecified_comembership` | 计划书预先写下的 24 对恶性状态 × TME 节点的共成员度、零分布、遮蔽后中位数 |
| `fig4_node_definition_sensitivity` | 8 种节点定义和逐个去掉一个 MP 时的模块保留、恶性占比、恶性–TME 边、成对 r 一致性 |

## 表（`tables/`）

**重拟合（`refits/`）**

- `refit_summary.json`：观察值、各零分布的分位数与置换 p、同种子重现检查。
- `permblock_refits.tsv`、`permall_refits.tsv`、`unitmask_refits.tsv`、`dropnode_refits.tsv`、`dropmal_refits.tsv`：每次重拟合一行，列为统计量和与 13 个模块的最佳余弦（`cos_CMxx`）、前 15 节点重合数（`top15_CMxx`）。
- `module_stability.tsv`：每个模块的汇总。
- `dropnode_by_node.tsv`：去掉每个节点后最差的模块。
- `dropmal_tme_only_same_units.tsv`：只用 TME 节点、同样 901 个单元时，与 R4/K15 的对应。
- `comembership_block_permutation.tsv`：1,100 对共成员度、块置换零分布、遮蔽重拟合，`prespecified_in_plan` 标出计划书中的对。

**成对相关的全族检验（`pairs/`）**

- `first_version/`：第一版设计；其余子目录为各节点方案。
- 每个目录有 `malignant_TME_pairs_maxT.tsv`（列 `p_perm_two_sided`、`p_maxT_two_sided`、`p_minP_two_sided`）和 `maxT_summary.json`。

**节点定义敏感性（`variants/`）**

- `variant_comparison.tsv`：每个方案 K=13 的统计量。
- `variant_rank_survey.tsv`：三个方案 K=2–20 的 cophenetic 与按论文规则选出的秩。
- `variant_summary.json`。
- `variants_summary.json`：各方案的节点数与未归类比例、细胞级标签一致率、作者得分分位数。
- `state_share_of_malignant_cells_by_variant.tsv`。
- `node_frequency_agreement_vs_base.tsv`：每个 MP 的单元频率与第一版的 Spearman。

**细胞对账（`reconcile/`）**

- `reconcile_summary.json`、`call_by_membership.tsv`、`integration_v2_only_reason_by_call.tsv`、`integration_v2_only_by_source_and_call.tsv`、`source_membership.tsv`、`samples_absent_from_tme_v1.tsv`（按来源汇总）。

## 读表时要记住的

- 只解读置换 p。`cm_network` 输出里的 `pval`、`pval_fdr` 是建边阈值，不作为证据。
- 块置换 200 次，p 的下限 0.005；全节点置换 100 次，下限 0.0099；minP 50,000 次，可分辨的最小调整 p 约 0.02。
- 余弦对由单个高权重节点主导的模块区分力弱，要和 `permall_null_cos_q95` 一起看。
