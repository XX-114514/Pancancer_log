# 升级稿　Results 段草稿：Fig. 1–3（2026-12-14）

对应[提纲 v2](UPGRADE_OUTLINE_20261213.md) 第 3 节。文体照 v3 第 6 节：段首 run-in 小标题、英式拼写（tumour / programme / artefact / analysed）、过去时、明写 n 与预登记状态、阴性结果照常写。

每节后面的「不可说」是写作时的护栏，不进稿子。数字出处见末尾核对表。

---

## 1. The two CD4⁺ partners of Tex remain separable after conditioning

> **Cohort.** We assembled 72 patients with colorectal cancer from four sources, using the curated T-cell states and lineage-internal denominators defined previously (Tph/CD4⁺, Treg/CD4⁺, Tex/CD8⁺). Correlations were computed after within-source centring and combined across sources; intervals are 95th percentiles from 10,000 patient resamples drawn within source, each re-centred after resampling.
>
> **Conditional structure.** Marginal correlations were 0.641 (Tex–Tph), 0.544 (Tex–Treg) and 0.335 (Tph–Treg). Conditioning each Tex edge on the other CD4⁺ partner retained both: Tex–Tph given Treg was 0.580 (0.406–0.716) and Tex–Treg given Tph was 0.456 (0.239–0.630). Conditioning the Tph–Treg correlation on Tex reduced it to −0.021 (−0.237–0.228). The two partners therefore did not substitute for one another, and their mutual correlation was accounted for by their shared association with Tex.
>
> **Marker dependence.** To test whether the result depended on the genes used to define the fine states, we removed every gene shared with the fine panels from the classification features and retrained on the original reference. This is a re-training of the same patients, not an independent cohort. The conditional estimates were 0.543 (0.357–0.706), 0.479 (0.285–0.647) and −0.063 (−0.278–0.159).
>
> **Source composition.** GSE205506 is a neoadjuvant trial; 13 tumour records corresponding to 13 patients entered the cohort, 7 after treatment and 6 untreated. Excluding the study left 59 patients, with conditional estimates of 0.531 and 0.462. GSE178341 overlaps the study of Pelka and colleagues, so this cohort is not an independent replication of that work.

**不可说**：两个伙伴「严格独立」—— Tph–Treg|Tex 的区间仍允许约 ±0.23。也不可把条件化本身当作因果分离：Tex 可能是共同环境的读数，也可能同时受两个伙伴影响，条件化在这两种情形下都会引入偏差。这一点放讨论，不放结果段。

---

## 2. Malignant MHC-II tracks the helper partner, and the contrast attenuates under inflammation covariates

> **Partner contrast.** In the same 72 patients, malignant-cell MHC-II expression was correlated with Tph/CD4⁺ after conditioning on Tex (0.418, 0.102–0.671) but not with Treg/CD4⁺ (−0.161, −0.346–0.035). The difference between the two partial correlations was 0.579 (0.206–0.929), and 0.508 (0.119–0.871) after the marker-dropped retraining described above. Excluding the neoadjuvant trial gave 0.611 (0.208–0.970) in 59 patients.
>
> **Adjustment ladder.** We next asked how far the contrast survived adjustment for the shared interferon axis. This analysis uses a different estimand — the difference between the standardised regression coefficients of Tph and Treg in a model that also contains Tex and source terms — so its values are not continuous with the partial-correlation difference above and the two are reported separately (Methods). On that scale the unadjusted contrast was 0.602 (0.097–1.106). Adjusting for tumour purity and immune content alone left it unchanged (0.608, 0.082–1.133). Adding interferon-stimulated genes, IFNG and MHC-I reduced it to 0.305 (−0.219–0.829); adding the CXCR3 ligands alone gave 0.388 (−0.110–0.886); all five covariates together gave 0.308 (−0.227–0.843); and the full set with the CXCR3 ligands gave 0.240 (−0.263–0.744). The covariates therefore contributed unequally: the two composition covariates accounted for none of the attenuation, the CXCR3 ligands alone for part of it, and the interferon block for the largest single share. Every rung beyond the composition covariates had an interval spanning zero. The corresponding joint contrast for the CXCR3 ligands themselves was 0.066. Leaving out each source in turn gave contrasts of 0.185–0.391 for the fully adjusted model; removing the source that overlaps the study in which this tissue organisation was first described strengthened rather than weakened the contrast, to 0.781 unadjusted and 0.527 under the five covariates.
>
> **A second adjustment set.** Under an alternative set that additionally used the available mismatch-repair status, the contrast was 0.261 (−0.230–0.708) and the interaction term was 0.201 (−0.463–0.864). Adding MHC-II to the model raised the pooled leave-one-source relative error by 42.1%.
>
> **Reading.** The partial-correlation difference of 0.579 (0.206–0.929) is the estimate we carry forward; the coefficient-scale values describe how far it survives adjustment and are not comparable with it. The contrast was positive under every model but its interval included zero once the shared interferon axis was adjusted, and no rung of the ladder met the corrected significance threshold at any point, the unadjusted contrast included (smallest q = 0.080). Attenuation of this kind is compatible with a common inflammatory background; it is also compatible with adjustment for variables that lie on the pathway, with collinearity among the covariates, and with the size of the cohort. These possibilities are not separable here.

**不可说**：「抗原呈递特异」。也不要把 0.602 → 0.240 读成「效应消失」或「效应被证伪」—— 区间宽到既容得下真效应也容得下零。把整条阶梯画进主图，别把它藏进补图：这是本节的诚实度所在。

---

## 3. The two partners have different tissue correlates

> **Axis.** In the pan-cancer tumour microenvironment atlas, a multicellular expression axis recovered by multi-view factor analysis (F10) loaded on myeloid SPP1, APOE and GPNMB, stromal CTHRC1 and FN1, and endothelial ESM1 and ANGPT2 (1,094 sample units, 64 sources). The malignancy-inclusive fit of the whole atlas contained a single malignant–microenvironment coupling factor, which corresponded to this axis at a weight correlation of 0.46 and loaded on a partly different gene set: myeloid CXCL1, CXCL2, CXCL3, SPP1, ADM and VEGFA, stromal MMP1, IL11, CTHRC1 and COL1A1, and endothelial PGF and ACKR3. Its coupling to each microenvironment view was retained at 94–100% when restricted to high-confidence malignant cells, and it was recovered with a weight correlation of 0.975 when refitted on the strictest tier, so it is not an artefact of normal epithelium admixture. Its T/NK view, however, loaded FOXP3 and CXCL13 together, so the partner comparison below is drawn only from the fit in which the axis was defined. Within triple-negative breast cancer sections it co-varied across lineages within sections (r 0.06–0.22; gene-matched null P=0.005) and malignant hypoxia scores rose with distance from vessels (ρ 0.67, 42 of 44 patients).
>
> **Dissociation.** We transferred the curated T-cell states to the atlas and tested the axis against the three T-cell nodes in 50 sources and 649 sample units not contributing to the reference, using within-source rank correlations and 10,000 within-source permutations. The axis was correlated with Treg/CD4⁺ (0.44, P=0.0001; positive in 45 of 50 sources) and with Tex/CD8⁺ (0.35, P=0.0001; 39 of 50), but only weakly with Tph/CD4⁺ (0.12, P=0.0035; positive in 30 of 50). Refitting without the T/NK view gave 0.41, 0.31 and 0.14, and these are the estimates we quote, since the fit containing the T/NK view shares expression with the nodes being tested. The direction of the contrast is opposite to that of the malignant MHC-II contrast in Section 2: the epithelial antigen-presentation correlate favoured the helper partner, whereas the myeloid–stromal–endothelial correlate favoured the regulatory partner.
>
> **Stress.** The axis was essentially uncorrelated with the dissociation-stress factor within source (r 0.02; 0.15 for the T/NK-free refit), and adjusting for that factor left the three estimates unchanged (0.35, 0.45 and 0.12). The stress factor was itself correlated with all three nodes (0.18, 0.25 and 0.23), so it is a shared confounder of the proportions rather than an explanation of the dissociation.
>
> **Coupling.** The Treg–Tex coupling reported previously was reproduced in these retained sources (r₀ 0.42, P=0.0001). Conditioning on the axis reduced it to 0.31, an attenuation of 26%; conditioning on the T/NK-free refit gave 0.41 to 0.32, an attenuation of 21%. Conditioning on malignant-cell fraction attenuated the coupling by 2% (P=0.0002), although the axis itself was correlated with that fraction (r 0.33). Most of the coupling was therefore not accounted for by the axis, and we describe it as a partly shared tissue context rather than as remodelling-driven.
>
> **Robustness and limits.** Removing low-depth T cells (46 sources, 603 units) gave 0.33, 0.41 and 0.07, the last no longer supported (P=0.08); using all sources (52 sources, 702 units) gave 0.36, 0.45 and 0.13. The axis did not meet the pre-specified criteria at a 50-cell threshold (permutation P=0.294) and had the weakest statistical support of the three factors that passed. Label transfer was validated in six reference sources only (leave-one-source ρ 0.72–0.95 for Tex and 0.76–0.95 for Treg in five of six; the exception, GSE256326, contributed five units), and predicted Treg fractions were about half of the curated values, so ranks rather than absolute fractions should be read. The two sides of the dissociation come from different cohorts, estimators and adjustment sets and are reported side by side; their effect sizes are not comparable.

**不可说**（这一节最容易越界）：
- 不可说「Tph 与重塑轴无关」。0.07、P=0.08 是未获支持，不是零。
- 不可说两条通路独立或互斥，只可说**相关物不同**。
- 不可画对称双箭头模式图。
- 不可比较 0.418 与 0.44 的大小 —— 一个是偏相关、一个是来源内秩相关。

---

## 图注草稿

> **Figure 1. The two CD4⁺ partners of Tex remain separable after conditioning.** (a) Marginal and partial correlations among Tph/CD4⁺, Treg/CD4⁺ and Tex/CD8⁺ in 72 patients with colorectal cancer from four sources; bars are 95th percentiles from 10,000 within-source patient resamples, each re-centred after resampling. (b) The same estimates after removal of fine-panel genes from the classification features and retraining on the original reference; the same patients, not an independent cohort. (c) Estimates after exclusion of the neoadjuvant trial GSE205506 (59 patients).

> **Figure 2. Malignant MHC-II tracks the helper partner, and the contrast attenuates under inflammation covariates.** (a) Partial correlations of malignant-cell MHC-II with each CD4⁺ partner, conditioned on Tex, and their difference (0.579, 0.206–0.929), with the marker-dropped retraining and the trial-excluded cohort. Panel (a) carries the headline estimate for this figure. (b) A separate estimand — the difference between the standardised regression coefficients of Tph and Treg, in models that also contain Tex and source terms — under covariate sets added in the order reported, from unadjusted to the full set with CXCR3 ligands; the joint contrast for the CXCR3 ligands is shown separately. (c) Leave-one-source values on that same coefficient scale, and the alternative adjustment set using available mismatch-repair status with its interaction term. Panels (b) and (c) are not on the scale of panel (a) and the two are not to be read as one series; intervals in (b) and (c) are HC3 95% intervals. The contrast is positive under every model and includes zero after adjustment for the shared interferon axis.

> **Figure 3. The two partners have different tissue correlates.** (a) Loadings of the myeloid–stromal–endothelial axis (F10) by view, with the malignancy-inclusive counterpart and its high-confidence-malignant and strict-tier refits. (b) Within-section cross-lineage co-variation and the hypoxia–vessel-distance relationship in triple-negative breast cancer (44 patients). (c) Within-source rank correlations of the axis with Tph/CD4⁺, Treg/CD4⁺ and Tex/CD8⁺ in 50 sources and 649 units not contributing to the reference, for the main fit and the T/NK-free refit; points are per-source estimates, with the number of sources positive. (d) The same estimates after adjustment for the dissociation-stress factor. (e) Attenuation of the Treg–Tex coupling on conditioning on the axis, the T/NK-free refit, and malignant-cell fraction. Estimates in (c)–(e) are not on the same scale as the partial correlations in Figure 2 and are not compared with them.

---

## 数字核对表

| 段落 | 数字 | 出处 |
|---|---|---|
| 1 条件结构 / 边际 | 0.580 / 0.456 / −0.021；0.641 / 0.544 / 0.335 | T4.15 `conditional.tsv`、`index.html` 第 1 节 |
| 1 去标记重训 | 0.543 / 0.479 / −0.063 | 同上 |
| 1 GSE205506 | 13 记录 13 人（7 治疗后 / 6 未治疗）；59 人 0.531 / 0.462 | T4.15 `index.html` |
| 2 伙伴对比 | 0.418 [0.102, 0.671] / −0.161 [−0.346, 0.035] | T4.15 `conditional.tsv`、`intervals.tsv`（`II_Tph`、`II_Treg`） |
| 2 偏相关差 | 0.579 [0.206, 0.929]；重训 0.508；去试验 0.611 [0.208, 0.970] | T4.15 `intervals.tsv` 的 **`II_partial_diff`**（= 0.4181 − (−0.1608)，已验算） |
| 2 调整阶梯（六档全区间） | 0.602 [0.097, 1.106] → 0.608 [0.082, 1.133] → 0.305 [−0.219, 0.829] → 0.388 [−0.110, 0.886] → 0.308 [−0.227, 0.843] → 0.240 [−0.263, 0.744]；配体 0.066；留一 0.185–0.391 | `T417/blocks.tsv`，`dataset=data`、`target=MHCII`、`omit=none`（**标准化系数差，另一口径**） | ✓ 验算 |
| 2 第二套调整 | 0.261 [−0.230, 0.708]；β 0.201；误差 +42.1% | T4.13 / T4.14 |
| 3 轴的构成与验证 | **tme_v1 F10**：SPP1/APOE/GPNMB、CTHRC1/FN1、ESM1/ANGPT2。**integration_v2 F9**（唯一耦合因子）：CXCL3/CXCL1/SPP1/ADM/VEGFA、MMP1/IL11/CTHRC1、PGF/ACKR3；1,094 单位 64 来源；strict 保留 0.942–0.976；重拟合匹配 **r 0.975**（非 0.93） | `2026-12-09/integration_v2_MOFAcell_malignant_view_v1/{top30_weights_by_view,refit_strict__weight_match_vs_main,tier_coupling,match_to_pilot}.tsv`、`posthoc_summary.json` | ✓ 逐表验算 |
| 3 TNBC 分谱系 | stromal 0.171 (93.0%)、myeloid 0.217 (95.0%)、endothelial 0.125 (76.5%)、**T_NK 0.057 (74.2%, p 0.010)**；缺氧 0.666 (42/44) | `2026-12-09/F9_spatial_TNBC_v1/summary_main.json` | ✓ 验算 |
| 3 TNBC 空间 | r 0.06–0.22，基因零 P=0.005；ρ 0.67，42/44 | `20261209_F9_spatial_TNBC_v1.md` |
| 3 解离三列 | 0.44 (45/50) / 0.35 (39/50) / 0.12 (30/50)；F10′ 0.41 / 0.31 / 0.14 | 任务日志 `ce8be96` v6 节 |
| 3 应激 | F10–F6 r 0.02（F10′ 0.15）；控后 0.35 / 0.45 / 0.12；F6 自身 0.18 / 0.25 / 0.23 | 同上 v7 节 |
| 3 耦联 | r₀ 0.42；控 F10 → 0.31（26%）；控 F10′ 0.41 → 0.32（21%）；控恶性比例 2%（P=0.0002），F10–恶性 r 0.33 | 同上 |
| 3 稳健性 | 去低深度 46 来源 603 单位 → 0.33 / 0.41 / 0.07 (P=0.08)；全来源 52 / 702 → 0.36 / 0.45 / 0.13；门槛 50 P=0.294 | 同上 |
| 3 标签迁移 | 276,787 参考细胞 4,574 基因；留一 ρ Tex 0.72–0.95、Treg 0.76–0.95（各 5/6）；GSE256326 仅 5 单位；Treg 约为原稿一半 | 同上 v6 节 |

### ⚠️ 核对时查出的事：「MHC-II 偏向 Tph」有**四种口径**，数值从 0.46 到 0.68 不等

逐表验算后确认，这四个数算的不是同一件事，彼此**不可比、不可连成一条曲线**：

| 值 | 估计量 | 是否控 Tex | 出处 |
|---|---|---|---|
| **0.579** [0.206, 0.929] | 两个偏相关之差 | 是 | T4.15 `intervals.tsv` `II_partial_diff` |
| 0.461 [0.191, 0.721] | MHC-II 与标准化后 (Tph − Treg) 差向量的相关 | **否** | T4.15 `contrast.tsv`，`analyze.py` 第 36 行 |
| 0.677 (q 0.0867) | 标准化回归系数差 βTph−βTreg（含 Tex、另一伙伴、来源固定效应） | 是 | T4.16 |
| 0.602 → 0.240 | 标准化回归系数差（按来源及已知 MMR 分层） | 是 | T4.17 第 04 节 |

**已处理**：草稿 §2 现在明写阶梯是另一个估计量、与上面的偏相关差不连续，两者分别报告。

**已定（2026-12-14）**：
1. **主数字 = 0.579（偏相关差，`II_partial_diff`）**，进 Fig. 2a 与摘要。理由：与 Fig. 1 的条件化框架同源，读者不换标度。0.677（T4.16）与 0.602 → 0.240（T4.17）降为衰减分析与敏感性，只进 Fig. 2b–2c，且必须标明是**标准化系数差**这一另一标度。
2. `contrast.tsv` 的 0.461 **全篇不用**（未控 Tex，与框架不一致）。草稿未引用；后续写作也不要从 T4.15 的表里误取。
3. 摘要与讨论凡提「偏向」的量，一律用 0.579 及其区间；任何其他数字出现时必须紧跟口径说明。

---

## 方法节要加的两段定义（提纲第 5 节已同步）

> **Partner contrast (partial-correlation scale).** Partial correlations of malignant MHC-II with Tph/CD4⁺ and with Treg/CD4⁺ were computed after within-source centring, each conditioned on Tex/CD8⁺, and their difference was taken. Intervals are 95th percentiles from 10,000 within-source patient resamples, re-centred after each resample. This is the partner contrast reported in the abstract and in Figure 2a.
>
> **Adjusted partner contrast (coefficient scale).** Separately, the difference between the standardised regression coefficients of Tph and Treg was estimated in models that always contained Tex and both partners, with variables centred within strata of source × available mismatch-repair status and indicators for those strata included, recomputed as covariate sets were added. The covariate sets were, in order: none; immune content and tumour purity; interferon-stimulated genes, IFNG and MHC-I; the CXCR3 ligand score; all five; and all five with the CXCR3 ligand score. Intervals are HC3 95% intervals, and q values were controlled by Benjamini–Hochberg within each dataset × leave-one-source family. This quantity describes how far the contrast survives adjustment; it is not on the scale of the partial-correlation difference and the two are not reported as one series.

## 还缺什么才能定稿

1. ~~Fig. 3a–3b 的图源数据不在本地~~ —— **3b 已解除**：全部源数据早在公共库 `inventories/analysis/2026-12-09/` 的三个清单里（`integration_v2_MOFAcell_malignant_view_v1`、`F9_spatial_TNBC_v1`、`F9_spatial_replication_RCC_MEL_v1`），不在受控环境，详见 `FIG3B_SOURCES_20261214.md`。**仍缺 3a** 的 tme_v1 侧 F10 逐来源表（`association.tsv`、`partial.tsv`、`units.tsv`，服务器 `/data4/01.projects/USER002/01.xiongxin`）—— 点估计已记录，缺的只是画图用的逐例值。
2. **Fig. 2b 的阶梯** 目前只有四个点的数值，没有每一级的区间（只有末级 [−0.263, 0.744]）。要画森林图得补中间两级的区间。
3. ~~「pre-specified order」~~ 已处理：无法从记录确认 T4.17 第 04 节的阶梯顺序是运行前写定的，草稿已改为中性表述（"We next asked how far the contrast survived adjustment…"），不声称预登记。若后来查到确有预登记，可以再加回去。

## 已核对（逐表验算，2026-12-14）

Fig. 1 与 Fig. 2 的全部点估计与区间已对 `T415_20261213/intervals.tsv`、`conditional.tsv` 逐行核过，七项全部吻合到三位小数：Tex_Tph 0.5797 [0.4057, 0.7163]、Tex_Treg 0.4555 [0.2390, 0.6296]、Tph_Treg −0.0210 [−0.2366, 0.2275]、II_Tph 0.4181 [0.1019, 0.6706]、II_Treg −0.1608 [−0.3464, 0.0350]、II_partial_diff 0.5788 [0.2056, 0.9285]、refit 同项 0.5079 [0.1188, 0.8714]。Fig. 3 的数字对任务日志 `ce8be96` 的 v6、v7 两节核过。
