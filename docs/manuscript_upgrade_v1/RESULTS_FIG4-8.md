# 升级稿　Results 段草稿：Fig. 4–8（2026-12-14）

接 [Fig. 1–3 草稿](RESULTS_DRAFT_FIG1-3_20261214.md)，对应[提纲 v2](UPGRADE_OUTLINE_20261213.md) 第 3 节。文体同前。

**写作前查出的第二个口径问题见末尾 ⚠️ —— 提纲 Fig. 4 整张表引的是去标记重训，不是主模型。本草稿已改用主模型。**

---

## 4. What the fine states add

> **Proxies.** Fine states were represented as continuous proxies rather than as cell calls: for each cell, the parent-class probability was multiplied by an indicator for detection of any gene in the panel and divided by the summed parent probability. Panels were not mutually exclusive, and three denominators were available (within parent, across the whole CD4⁺ or CD8⁺ compartment, and a two-gene version). Held-out classifier performance for the parent classes was AUC 0.869–0.937 for Tph, 0.973–0.976 for Treg and 0.900–0.931 for Tex, measured in the two reference sources not used for training; the accuracy of the fine proxies themselves was not validated.
>
> **Direction along the exhaustion axis.** Within the Tex compartment, the terminal (HAVCR2, ENTPD1, LAG3) and tumour-reactive (ENTPD1, ITGAE, CXCL13) proxies were correlated with Tph/CD4⁺ (0.448 and 0.480, q 0.0009 and 0.0007) and, less strongly, with Treg/CD4⁺ (0.405 and 0.351, q 0.0028 and 0.0063). The precursor proxy (TCF7, SLAMF6, IL7R) was negative for both but was not supported in the primary model (−0.176, q 0.180 for Tph; −0.167, q 0.216 for Treg); after the marker-dropped retraining it was −0.282 (q 0.017) and −0.228 (q 0.079). We therefore report the direction as consistent across models and the precursor contrast as supported only after retraining.
>
> **Which CD4⁺ states.** Tex/CD8⁺ was correlated with the helper proxy of Tph (CXCL13, IL21, MAF; 0.627, q 0.0007), with the activated Treg proxy (CCR8, TNFRSF18, TNFRSF4; 0.395, q 0.0028) and with the retention proxy (ITGAE, CD69, CXCR6; 0.309, q 0.020), but not with the follicular proxy (CXCR5, BCL6, IL21; 0.180, q 0.162). Malignant MHC-II was correlated with the helper proxy (0.345, q 0.0094) and with none of the others (follicular −0.117, activated 0.000, retention 0.082; q ≥ 0.35). The association of malignant MHC-II with the helper partner was therefore specific to the CXCL13-containing helper proxy among the CD4⁺ panels tested.

**不可说**：把这些代理当细胞类型计数或亚群频率 —— 各面板非互斥，父类概率加权。也不可因 follicular 不显著就说「Tfh 不参与」：CXCR5 在这些数据里检出极低（见 Fig. 6 的 18/1,340）。

---

## 5. No Treg-specific tissue environment among the indicators tested

> **Design.** For each of 19 tissue-environment indicators we fitted a separate model containing Tex, Tph, Treg and source terms, and tested the difference between the standardised coefficients of Tph and Treg. A positive difference indicates a steeper slope with Tph at the same levels of Tex and of the other partner. Cell nodes are lineage-internal frequencies; lineages not captured were treated as missing. q values are Benjamini–Hochberg across the 19 indicators of one model.
>
> **Result.** No indicator reached q < 0.05. The largest differences were malignant MHC-II (0.677, 0.187–1.167; P=0.0075, q=0.087) and the mean of CXCL9, CXCL10 and CXCL11 in the malignant pseudo-bulk (0.401, 0.103–0.699; P=0.0091, q=0.087), followed by a germinal-centre-like B-cell fraction (0.439, 0.069–0.808; q=0.131). Hypoxia was flat (−0.045, −0.497–0.406; q=0.888). The most negative values were cDC1 (−0.434), tip-like endothelium (−0.347), FOLR2⁺ macrophages (−0.315) and LAMP3⁺ dendritic cells (−0.285), none supported after correction.
>
> **Robustness.** Excluding the neoadjuvant trial (59 patients) gave 0.674 for MHC-II and 0.375 for the CXCR3 ligands; the marker-dropped retraining gave 0.558 (0.048–1.068) for MHC-II. Under an interferon-adjusted variant the MHC-II difference was 0.308 (−0.227–0.843) and under a rank-based variant 0.372 (−0.138–0.882).
>
> **Reading.** Among the indicators tested, antigen presentation and the CXCR3 ligands were the only candidates for a partner-distinguishing environment, and neither survived correction across 19 indicators. Dendritic-cell, macrophage, inflammatory-fibroblast and endothelial nodes did not constitute a Treg-specific environment. The germinal-centre-like fraction is a proportion within B cells and is not a count of tertiary lymphoid structures.

**不可说**：把任何一项当阳性 —— 全表无 q<0.05。特别注意：去试验队列里尖端内皮为 −0.513（区间 −0.983 至 −0.044，不含零），干扰素调整下 cDC1 为 −0.533（−1.006 至 −0.060），**这两项区间不含零但 q 未过**，不可单独拎出来当发现。

---

## 6. Regional co-occurrence rather than contact

> **Data and curation.** We analysed 19 regions of a published colorectal cancer Xenium archive, comprising 4,513,027 segmented objects. Using the authors' polygons and final sample list we excluded two duplicated tumour tissues and one duplicated normal tissue; requiring ≥15 transcripts and <2 control codewords left 3,720,548 objects on the list, and removing every ambiguous record with a barcode repeated across regions left 3,704,981 cells. Fifteen tumour-centre, 11 margin and 11 normal sections from 15 patients entered the analysis. We did not repeat image segmentation. Normal regions still contained cells the authors had labelled as cancer cells, which we did not interpret as confirmed malignancy.
>
> **Phenotypes.** Among author-labelled T cells, CD4 and CD8A/B detection was mutually exclusive. We defined A as CXCL13⁺ FOXP3-undetected CD4⁺ cells and B as FOXP3⁺ CXCL13-undetected cells, retaining double-positive cells in the denominator; tumour centres contained 1,340 A, 2,451 B and 236 double-positive cells. Only 18 A cells had detectable CXCR5, so Tph and Tfh cannot be separated here. Tex-like cells were CD8⁺ cells with at least one of PDCD1, HAVCR2, LAG3 and ENTPD1 detected, or at least two in a strict version.
>
> **Patient-level association.** In the 14 patients with ≥20 centre CD8⁺ cells, the Tex-like fraction was correlated with A/CD4⁺ (ρ 0.741, q 0.015; within-round permutation P=0.0059), and with B/CD4⁺ only weakly (ρ 0.253). The strict definition gave 0.732 and excluding the two patients with the most A cells gave 0.699. The difference between the two correlations was 0.488, with a 95% interval of −0.167 to 1.188 from 10,000 patient resamples, so these data do not establish that the branches are mutually exclusive. At the margin the difference was −0.191, also spanning zero. Malignant CD74 in the centre was correlated with A/CD4⁺ (ρ 0.657, q 0.033), and 0.643 after excluding malignant cells positive for PTPRC, CD68 or CD14. A B-cell fraction used as a specificity control was uncorrelated (ρ 0.054).
>
> **Spatial scale.** Relative to B cells, A cells in tumour centres had a higher fraction of CXCL9/CXCL10-positive neighbours within 30 µm: median difference +5.90 percentage points, positive in 11 of 11 patients (q 0.0059). Subtracting the 60–100 µm ring left +3.41 points (10 of 11, q 0.029). Restricting the comparison to 200 µm grid squares containing both populations left +0.77 points, positive in 5 of 9 (q 0.539). Normal tissue was concordant in 7 of 7 and the margin in 7 of 9.
>
> **Which cells carry the ligands.** Using lineage-specific denominators, the excess of ligand-positive neighbours around A cells was +7.32 points for fibroblasts (11 of 11, q 0.0029), +9.75 for myeloid cells (10 of 11, q 0.028) and +3.10 for malignant cells (8 of 10, q 0.105). For malignant cells the near-minus-far contrast was supported (q 0.041) but did not reproduce in the matched-grid comparison (q 1.0), and the fibroblast and myeloid preferences likewise fell to +0.24 and +0.70 points in matched grids (q 1.0 and 0.46). Malignant cells accounted for about half of all ligand-positive cells in tumour centres. Within CD8⁺ cells the Tex-like neighbour difference was +9.45 points in eight patients (q 0.156), and the CD74 neighbourhood difference was not supported (q 0.695).
>
> **Regional change (post hoc).** Across 11 paired centre-minus-margin comparisons, the change in the malignant CXCL9/CXCL10-positive fraction tracked the change in A as a fraction of all cells (ρ 0.800), as did the corresponding non-malignant value (ρ 0.791; both q 0.039). The change in the A-to-B log ratio gave ρ 0.636 (q 0.101). The paired change in Tex-like cells against A/CD4⁺ was 0.173. Paired fractions are shares of all cells, not densities per square millimetre, and lesions from the same patient do not support inference about progression in time.
>
> **Reading.** The association is regional. Every contact-scale test — the matched-grid comparison overall, the matched-grid comparison within each lineage, and the CD74 neighbourhood — failed to support a local preference, while every regional-scale test supported one. Mixed segmentation and transcript spillover cannot be excluded as contributors at the smallest scales.

**不可说**：直接接触、抗原呈递事件、把配体唯一归给肿瘤细胞、从中心/边缘差推时间演进。也不可把「正常区 7/7 同向」当作肿瘤特异性的反证 —— 正常区 n 小且同样是区域尺度。

---

## 7. A protein-level check and its batch structure

> **Data.** An imaging mass cytometry dataset from the same project provided 714,757 cells in 58 images under 37 patient keys, 28 from tumour centres and 30 from margins. We treated the file key as the unit, did not reconcile it against the published enrolment, and did not pair it with the Xenium data; the two platforms were analysed independently.
>
> **Result.** In the 19 centre images with ≥100 malignant cells and ≥20 conventional CD4⁺ plus Treg cells, mean malignant HLA-DR was correlated with log[(conventional CD4⁺ + 0.5)/(Treg + 0.5)] (ρ 0.644, q 0.018). Restricting to malignant cells in the upper half of within-image keratin and the lower half of CD45 raised this to 0.730 (q 0.0047), with leave-one-image values of 0.690–0.785.
>
> **Batch structure.** Stratifying by the thematic microarray inferred from file names and correlating rank residuals gave 0.459 with a permutation P of 0.080. Adjusting additionally for macrophage HLA-DR and malignant-cell proportion gave 0.492 (approximate P=0.104). The strict version at the margin was 0.214. Neither the three nearest malignant cells nor PD-1 and CD39 on CD8⁺ cells supported the same conclusion (ρ −0.082 to −0.259, q ≥ 0.60).
>
> **Reading.** The protein data are concordant in direction with the transcript-level contrast and were obtained with a different measurement, but the association was not supported once array batch was taken into account. This dataset contains no CXCL13, so conventional CD4⁺ cells cannot be read as the helper partner.

**不可说**：把这节当确证。批次分层后 P=0.080 就是未获支持，写成「趋势一致但未达显著」而不是「验证了」。

---

## 8. The tissue context of the remodelling axis, and its limits

> **Replication of the axis.** Against the pre-specified requirement that both the cross-lineage co-variation and the hypoxia–vessel relationship hold, neither replication cohort replicated fully. In clear-cell renal carcinoma (10 patients) the cross-lineage co-variation held under all settings (r 0.08–0.25) but malignant hypoxia did not vary with distance from vessels, which we interpret post hoc as compatible with constitutive HIF activation. In melanoma (15 sections) the hypoxia gradient held (ρ 0.73) but co-variation with the stromal compartment did not. The complete picture held only in triple-negative breast cancer, where it was also robust to edge removal and a 200 µm grid, lost support for T/NK cells at 50 µm and with lineage-specific genes, and where about one third of the vessel gradient was attributable to transcript spillover.
>
> **Pan-cancer spatial context.** Across 11 Xenium 5K cohorts analysed separately and matched afterwards, 10 cohorts spanning seven cancer types yielded stable structure and 10 modules recurring in at least three cancer types, grouped post hoc into six classes of which the lymphoid and vascular classes were the most stable. A randomised matching control recovered a mean of 2.8 and a maximum of 6 modules under the stricter setting, so roughly three of the ten may be incidental. Hypoxia programmes were lower near lymphoid modules in breast, lung and pancreatic cancer, with melanoma borderline, and remained lower after matching on distance to endothelium, a post hoc check. Lower hypoxia near vessels served as a positive control. The non-small-cell lung cohort did not pass the stability threshold.
>
> **Ligand–receptor chains.** Three candidate chains were examined and none was completed. CXCL8 was enriched in inflammatory fibroblasts but the atlas-wide contribution was predominantly myeloid, and endothelial CXCR2 was very rare; we therefore prioritised VEGFA–KDR instead. Endothelial PGF co-varied with sprouting, but total endothelial FLT1 did not support a chain in the same direction, and the planned functional work was deferred. In triple-negative breast cancer, strict matching supported ANGPT2 in tip-like cells and selectin enrichment in venous endothelium, but local CD8⁺ exclusion was not confirmed. Without empty-droplet controls, ambient RNA cannot be fully excluded.
>
> **Attenuation is not uniform.** In the two-source analysis, refitting without the T/NK view reduced the attenuation of the Treg–Tex coupling from 53% to 33%, and the attenuation came almost entirely from one source: in GSE294109 the coupling was essentially unchanged after conditioning on the T/NK-free factor (0.74 to 0.69). The discrepancy between the two strata persisted in the 649-unit analysis.
>
> **Reading.** The axis is visible within tissue and is not explained by normal-epithelial admixture, but its replication is partial, its pan-cancer module context is partly attributable to chance, and no ligand–receptor chain is established. Hypoxia itself did not distinguish the two CD4⁺ partners (Section 5), so the axis is reported as the tissue correlate of the regulatory partner and not as a mechanism.

**不可说**：完整泛癌重复、缺氧驱动、任何配体–受体通路。这一节的作用是划边界，不是加主张。

---

## 图注草稿

> **Figure 4. What the fine states add.** Within-parent continuous proxies for Tex, Tph and Treg fine states against partner fractions in 72 patients (primary model; the marker-dropped retraining is shown in Supplementary Fig. S3). Panels are grouped by parent; q values are Benjamini–Hochberg within each family of 14 tests. Panels are not mutually exclusive and are weighted by parent-class probability, and so are not cell counts.

> **Figure 5. No Treg-specific tissue environment among the indicators tested.** Differences between the standardised coefficients of Tph and Treg for 19 tissue-environment indicators, each from a separate model containing Tex, both partners and source terms. Bars are HC3 95% intervals; q values are Benjamini–Hochberg across the 19 indicators. No indicator reached q < 0.05. Insets show the trial-excluded, marker-dropped, interferon-adjusted and rank-based variants for the two largest differences.

> **Figure 6. Regional co-occurrence rather than contact.** (a) Curation of the Xenium archive, from 4,513,027 segmented objects to 3,704,981 analysed cells. (b) Patient-level correlations of the Tex-like fraction with A/CD4⁺ and B/CD4⁺ in tumour centres, with the strict definition and the B-cell control. (c) Excess of CXCL9/CXCL10-positive neighbours around A relative to B at 30 µm, after subtraction of the 60–100 µm ring, and within 200 µm grid squares containing both populations; points are patients. (d) The same contrast with lineage-specific denominators, near and matched. (e) Post hoc paired centre-minus-margin changes. Tests are exact sign-flip rank tests across patients; q values are grouped by zone, radius and denominator.

> **Figure 7. A protein-level check and its batch structure.** Mean malignant HLA-DR against the log ratio of conventional CD4⁺ to Treg cells in 19 centre images, ungated and under within-image keratin/CD45 gating, with leave-one-image values; and the same association after stratification by inferred array, after further adjustment for macrophage HLA-DR and malignant proportion, and at the margin. PD-1 and CD39 on CD8⁺ cells are shown for comparison. This dataset contains no CXCL13.

> **Figure 8. The tissue context of the remodelling axis, and its limits.** (a) Per-cohort outcome of the two pre-specified replication requirements in triple-negative breast cancer, clear-cell renal carcinoma and melanoma. (b) Recurring modules across 11 Xenium 5K cohorts with the randomised matching control. (c) Hypoxia near lymphoid modules by cancer type, before and after matching on distance to endothelium. (d) The three ligand–receptor chains examined, with the step at which each was not completed. (e) Source-stratified attenuation of the Treg–Tex coupling.

---

## 数字核对表（逐表验算，2026-12-14）

| 段落 | 数字 | 出处 | 状态 |
|---|---|---|---|
| 4 代理三列 | −0.176 (q 0.180) / 0.448 (q 0.00093) / 0.480 (q 0.0007)；Treg 侧 −0.167 / 0.405 / 0.351 | `T415/edges.tsv` CRC within | ✓ 验算 |
| 4 重训对应值 | −0.282 (q 0.0174) / 0.535 / 0.508 | `T415/refit_edges.tsv` | ✓ 验算 |
| 4 CD4 面板 | helperIn 0.627 (q 0.0007)、activatedIn 0.395、retentionIn 0.309、follicularIn 0.180 (q 0.162)；MHCII–helperIn 0.345 (q 0.0094)，其余 q ≥ 0.35 | `T415/edges.tsv` | ✓ 验算 |
| 4 AUC | Tph 0.869 / 0.937；Treg 0.973 / 0.976；Tex 0.900 / 0.931（GSE176021、GSE169246） | `T415/heldout_metrics.tsv` | ✓ 验算 |
| 5 前三与缺氧 | MHCII 0.677 [0.187, 1.167] P 0.0075 q 0.0867；CXCR3L 0.401 [0.103, 0.699]；B_GC 0.439 [0.069, 0.808] q 0.131；hyp −0.045 [−0.497, 0.406] q 0.888 | `T416/data_context.tsv` | ✓ 验算 |
| 5 变体 | noTrial 0.674 / 0.375；refit 0.558 [0.048, 1.068]；IFN 0.308 [−0.227, 0.843]；rank 0.372 [−0.138, 0.882] | `T416/data_context.tsv`、`refit_context.tsv` | ✓ 验算 |
| 6 入组 | 4,513,027 → 3,720,548 → 3,704,981；15/11/11 份，15 人；A 1,340、B 2,451、双阳 236、CXCR5 18 | `T417/index.html`、`qc.tsv` | ✓ 核对 |
| 6 患者级 | Tex_helper 0.741 (q 0.0154)、strict 0.732、CD74_helper 0.657 (q 0.0327)、filtered 0.643 (q 0.0341)、Bcell 0.054 | `T417/spatial.tsv` association_c | ✓ 验算 |
| 6 尺度 | near 0.0590 11/11 q 0.0059；ring 0.0341 10/11 q 0.0293；matched 0.00767 5/9 q 0.539；near_n 7/7 q 0.047；near_m 7/9 | `T417/spatial.tsv` | ✓ 验算 |
| 6 分谱系 | fibL 0.0732 11/11 q 0.0029（matched 0.0024, q 1.0）；myL 0.0975 10/11 q 0.0278（matched 0.0070, q 0.46）；tumorL 0.0310 q 0.105、ring q 0.041、matched q 1.0 | `T417/spatial.tsv` source_* | ✓ 验算 |
| 6 CD8 / CD74 | Tex 近邻 0.0945 n=8 q 0.156；CD74 0.0163 q 0.695 | `T417/spatial.tsv` near_c | ✓ 验算 |
| 7 IMC | all_ratio 0.644 q 0.0176；clean_ratio 0.730 q 0.00468；margin clean 0.214；PD1 −0.259、CD39 −0.082 | `T417/protein.tsv` | ✓ 验算 |
| 7 批次 | TMA 分层 0.459 P 0.080；再控巨噬 HLA-DR 与肿瘤比例 0.492 P≈0.104；留一 0.690–0.785 | T4.17 报告页第 04 节 | 报告页，未逐行复核 |
| 8 全部 | F9 重复、泛癌 Xenium、三条链条、两层不一致 | 各运行记录 + 任务日志 `ce8be96` | 运行记录，未逐行复核 |

---

## ⚠️ 第二个口径问题（与 Fig. 2 的阶梯同类）

**提纲 v2 的 Fig. 4 表（原 Fig. 3）整张引的是 `refit_edges.tsv`，即去标记重训，不是主模型 `edges.tsv`。** 两者差别不只是数值：

| 代理–对端 | 主模型 | 去标记重训 |
|---|---|---|
| precursorIn–Tph | −0.176，**q 0.180（未获支持）** | −0.282，q 0.0174（获支持） |
| terminalIn–Tph | 0.448 | 0.535 |
| reactiveIn–Tph | 0.480 | 0.508 |
| Tex–helperIn | 0.627 | 0.662 |
| MHCII–helperIn | 0.345 | 0.375 |

**要紧的是 precursor 那一行**：它只在重训里获得支持。重训本是稳健性检查，一个只在稳健性检查里出现的结果，分量比主模型里的**更轻**，不是更重。提纲把重训值当成主数字列出，等于把这一点反过来了。

**本草稿的处理**：§4 一律用主模型，precursor 明写「主模型未获支持，重训后 −0.282」，重训整表降入补图 S3。提纲待同步。

**顺带一条**：这说明 T4.15 的产物里主模型与重训两套表同名同形，很容易误取。建议在图源数据表里把文件名改成带 `_primary` / `_refit` 后缀，别只靠目录位置区分。
