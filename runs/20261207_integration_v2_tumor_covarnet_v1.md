# 20261207_integration_v2_tumor_covarnet_v1

[结果表与图](../inventories/analysis/2026-12-08/integration_v2_tumor_covarnet_v1/) · [脚本](../scripts/integration_v2_tumor_covarnet_v1/) · [任务日志](../logs/codex/2026/2026-12-08_integration-v2-tumor-covarnet.md) · [空间检验计划](../methods/vascular-niche-spatial-test-plan-v1-20261208.md)

问题：R4/K15 的 CoVarNet 只用了非恶性细胞。这次把恶性细胞状态作为节点加入，在 `integration_v2` 上重做模块发现，并对其中的血管模块（RGS5 周细胞 / ESM1 tip 内皮 / FOLR2 巨噬）检验“它是否与免疫浸润少并存”。

**结果：恶性状态主要自成一个增殖模块，与 TME 只有弱的成对相关。血管模块是血管新生状态模块而不是免疫模块；它与淋巴细胞少并存，内皮黏附分子的下降是亚群组成造成的，只有内皮 MHC-II 在亚群内部下调。全部是相关证据，没有空间或外部验证。**

运行目录：`${PANCANCER_ROOT}/Project_v5/runs/20261207_integration_v2_tumor_covarnet_v1/`。时间为服务器时钟（UTC+8），2026-12-07 至 12-08；UTC 记为 unknown。

## 输入

- `integration_v2.zarr`：4,720,931 细胞，72 来源；`X` 为 log 归一化值。
- `malignancy_v1`（scATOMIC + inferCNV）：恶性 1,214,740，不确定 367,692，非恶性 3,138,499。
- R4 注释与 R4/K15 频率表：1,196 单元 × 44 个 TME 节点，70 来源。
- `tme_v1.zarr`：内皮表达检验用，R4 节点级内皮细胞 119,770 个。
- Gavish 等 2023 的恶性 meta-program：作者仓库 `tiroshlab/3ca` 的 `MP_list.RDS.gz`，sha256 `cbf32d4a540d6b6cf27bd9b2e13d658c91918820bc1580053353bdfba315ec38`。

## 方法

1. **恶性状态节点**。取 41 个 MP 中 24 个非谱系特异的（编号见脚本 `KEEP`）。每个恶性细胞的得分是程序基因 `X` 的均值，在来源内对恶性细胞做 z 分数，最大 z ≥ 1 则归入该状态，否则记 `Mal_unassigned`。这不是 Gavish 原文的对照基因校正打分；24 个 MP 的取舍是本次运行自己定的。
2. **频率表**。恶性状态频率 = 状态细胞数 / 该单元恶性细胞数，追加到 R4 频率表。主设计 `tumor_units` 只保留恶性细胞 ≥ 50 的单元（901 个 × 69 节点）；敏感性设计 `all_units_author_zero` 保留全部 1,196 个单元，不足 50 的记 0。
3. **CoVarNet**。沿用冻结的作者代码：节点内 min-max，nsNMF，K=2–20，每个 K 30 个起点，论文规则选秩，`cm_network(top_n=15, corr=0.2, pval_fdr=0.05)`。
4. **推断规则**。关联只看来源内置换 p 和匹配零分布 p（匹配基因集或匹配节点组），不解释模型标准误和 Wald z。

第一版用手写的 9 个恶性程序（K=16），已被本版取代，产物保留在运行目录。

## 结果一：纳入恶性细胞的模块

- 未分配的恶性细胞 212,278 / 1,214,740（17.5%）；程序基因全部在 `integration_v2` 中。
- 主设计选出 K=13（cophenetic 0.884）。K=15–20 的值更高（0.90–0.91），但不构成论文规则要求的局部峰。
- CM06 是恶性细胞主导的模块（恶性节点权重 77%）：G2/M、G1/S、HMG-rich、MYC、翻译起始、蛋白酶体。
- 全局 53 条边：9 条恶性–恶性，1 条恶性–TME（`Secreted I`–`Str_Fib_CCL19`，r=0.241）。
- TME 模块保留：CM05（RGS5 周细胞 / ESM1 内皮 / FOLR2 巨噬）与 R4 CM12 余弦 0.979；13 个模块中 6 个与 R4 模块余弦 ≥ 0.9。
- 换种子重拟合（3 组 × 30 起点）：CM01、05、06、08、09、10、11 稳定（余弦中位数 0.92–1.00）；CM02、04 中等（0.83–0.84）；CM03、07、12、13 不稳定（0.43–0.65）。唯一的恶性–TME 边落在最不稳定的 CM13。
- 恶性状态 × TME 节点 1,100 对：来源内置换 5,000 次后 BH<0.05 的 57 对（正 23）。这 57 对在留一来源、留一癌种、恶性细胞下限 200 时符号全部不变。最强的是 `Secreted I`–`Fib_CCL19` 0.241、`EMT-II`–`CAF-inflam` 0.190、`Hypoxia`–`ESM1 内皮` 0.184、`G2/M`–`ESM1 内皮` 0.183、`IFN/MHC-II (I)`–`Tfh-like` 0.179。
- 敏感性设计：K=18，17 条恶性–恶性边，0 条恶性–TME 边；成对相关排序与主设计一致。

图：[模块权重](../inventories/analysis/2026-12-08/integration_v2_tumor_covarnet_v1/figures/fig1_module_weights_K13.png) · [恶性 × TME 成对相关](../inventories/analysis/2026-12-08/integration_v2_tumor_covarnet_v1/figures/fig2_malignant_TME_pairs.png) · [选秩与稳定性](../inventories/analysis/2026-12-08/integration_v2_tumor_covarnet_v1/figures/fig7_rank_and_stability.png)

## 结果二：血管模块与免疫浸润

评分 = 三个节点 min-max 频率的均值，不用 NMF 模块活性。浸润指标由 R4 八大类细胞计数得出。主结果限三个父类都 ≥ 20 个细胞的含肿瘤单元（454 个）。

| 浸润指标 | r | 置换 p | 去来源均值后 r | 480 个对照三元组中的位置 |
|---|---|---|---|---|
| 淋巴 /（淋巴 + 髓系） | −0.42 | 0.0002 | −0.35 | 最负 |
| 淋巴细胞 / 全部细胞 | −0.35 | 0.0002 | −0.27 | 最负 |
| 淋巴细胞 / TME | −0.33 | 0.0002 | −0.21 | 最负 |
| T / 免疫细胞 | −0.33 | 0.0002 | −0.26 | 最负 |
| T / TME | −0.28 | 0.001 | −0.17 | 最负 |
| CD8 T / TME | −0.21 | 0.001 | −0.16 | 第 11 |
| T /（T + 内皮 + 基质） | −0.22 | 0.035 | −0.09 | 第 3 |

- 单看 FOLR2 巨噬为 −0.42 到 −0.46，强于三元组；ESM1 内皮 −0.26 到 −0.31；周细胞约 −0.21。
- 最强的是淋巴对髓系的比例，T 相对血管 / 基质的量最弱。
- T 细胞内部：CD8 Tem GZMK 减少（−0.28，p=0.0002）；增殖 CD4 / CD8、Treg、Tex、IgG 浆细胞增加（0.09–0.19，p 0.003–0.02）。
- 其他模块评分：CM13（CCL19 成纤维 / 淋巴管 / DC / PI16）与浸润正相关 0.33–0.36，与血管评分 −0.51；CM04（GZMK Tem / ACKR1 静脉 / SMC）与血管评分 −0.47；CM02（Tex / Treg / NK-bright）只与 CD8 T 占比相关（0.13）。

图：[评分与浸润](../inventories/analysis/2026-12-08/integration_v2_tumor_covarnet_v1/figures/fig3_vascular_niche_vs_infiltration.png) · [评分与其他节点](../inventories/analysis/2026-12-08/integration_v2_tumor_covarnet_v1/figures/fig4_niche_vs_TME_nodes.png)

## 结果三：内皮细胞表达

基因集在看结果前写定（`gene_sets.json`）。每个单元 × 内皮亚群求平均表达；检验为来源内置换 5,000 次加表达量匹配的随机基因集 2,000 组。

- 全部血管内皮：黏附（ICAM1 / VCAM1 / SELE / SELP）r=−0.49，MHC-II r=−0.38，两道检验都通过；阳性对照（不含 ESM1 的血管新生基因集）r=0.71。
- 单个亚群内部：黏附基因集都过不了来源内置换（p 0.15–0.93）。同一单元内 tip 内皮的四个黏附基因在 93–100% 的单元（126 个，26 来源）低于静脉内皮。整体下降是静脉内皮占比低造成的组成效应。
- 趋化因子、MHC-I、抑制分子：所有分层无关联。
- MHC-II：以 ESM1 内皮占比为暴露，各亚群内部都更低（r −0.23 到 −0.34）。

## 结果四：MHC-II 扣除 T 细胞丰度和干扰素应答

偏相关，去掉来源均值、四项 T / 淋巴丰度指标、以及同一批内皮细胞的 IFN-γ 应答评分（不含 MHC-II 基因）。

- ESM1 占比：全调整后各亚群偏相关 −0.20 到 −0.44，置换 p 0.0002–0.02，基因零分布 p 0.0005–0.043，全部通过。
- 三元组评分：全部血管内皮、非 tip、动脉、毛细血管通过两道检验；静脉、capven 只过置换；tip 不成立。
- 内皮 MHC-II 与内皮干扰素应答相关 0.54–0.77，与 T 丰度相关 0.16–0.32，但二者都没有消掉生态位的关联。

图：[内皮基因集](../inventories/analysis/2026-12-08/integration_v2_tumor_covarnet_v1/figures/fig5_endothelial_genesets.png) · [MHC-II 偏相关](../inventories/analysis/2026-12-08/integration_v2_tumor_covarnet_v1/figures/fig6_endothelial_MHCII_partial.png)

## 结论边界

- 已观察事实是上面的相关和检验结果。“血管新生生态位抑制免疫浸润”是**假设**，本次运行没有检验方向。
- 模块活性最高的是肝细胞癌、肾细胞癌、膀胱癌、胰腺神经内分泌瘤、胶质瘤，九个癌种中位数为 0；器官成分明显。
- 周细胞占比在基质细胞内计算，成纤维少的肿瘤里会被动升高。
- 与三元组成员共用父类的节点（ACKR1 静脉、CCL19 成纤维、DC 等）的负相关含分母耦合，不作独立证据。
- 高 ESM1 单元里非 tip 内皮的血管新生基因也更高（亚群内 0.30–0.65），MHC-II 下调可能是同一血管新生激活状态的一部分。
- 细胞比例来自解离后的单细胞数据，受分选和解离偏差影响。单元不全等同于患者。
- 没有配对正常组织，无法检验“正常血管里是否也有同样的共变”。
- 没有做遮蔽重拟合和节点置换；没有空间验证和外部队列。
- 模块评分的节点集按权重占比 ≥ 7% 选取，NK-bright 因此出现在多个模块里。

## 产物

运行目录下 `outputs/gavish2023/`：`malignant_states/`（细胞级状态表为 PRIVATE，不进仓库）、`covarnet/<design>/{rank,export,summary}/`、`niche_infiltration/`、`endo_expression/`、`figures/`。进入本仓库的只有汇总表、图和脚本；单元级行、矩阵、细胞级表不进仓库。

## 2026-12-09 追加：更正与后续

- 更正：“13 个模块中 6 个与 R4 模块余弦 ≥ 0.9”按本运行的 `cosine_vs_R4K15.tsv` 应为 7 个（CM01 为 0.9008）。上文原文保留。
- 遮蔽重拟合、节点置换、MP 取舍与打分方法敏感性、细胞对账已完成，见 [20261209 运行记录](20261209_integration_v2_tumor_covarnet_robustness_v1.md)。其中“恶性状态自成增殖模块、恶性–TME 只有 1 条边”在恶性块置换下也会出现，不能作为恶性与 TME 无关的证据。
