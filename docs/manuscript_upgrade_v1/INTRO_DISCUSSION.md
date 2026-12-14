# 升级稿　Introduction 与 Discussion 草稿（2026-12-14）

配套：[提纲 v2](UPGRADE_OUTLINE_20261213.md) · [Fig. 1–3 结果段](RESULTS_DRAFT_FIG1-3_20261214.md) · [Fig. 4–8 结果段](RESULTS_DRAFT_FIG4-8_20261214.md)

文体照 v3：英式拼写、过去时、段首 run-in 小标题（Discussion 用）、阴性结果照常写、不声称首创。v3 的 Introduction 末段把本文预告为 "pre-registered for subsequent analysis"，所以本文开篇要接上那句。

---

## Introduction

> Exhausted CD8⁺ T cells in tumours are accompanied by particular CD4⁺ populations. In a pan-cancer composition atlas we recently described a module centred on exhausted, tumour-reactive CD8⁺ T cells (Tex) with two CD4⁺ partners — FOXP3⁺ regulatory T cells (Treg) and CXCL13⁺ peripheral-helper-like CD4⁺ T cells (Tph) — in which each partner co-varied with Tex while the two did not co-vary with each other [ref: v3]. The same configuration was recovered in a separately built identity reference, survived removal of any contributing source, and was re-discovered in two cohorts not used for discovery. Whether the two edges have different tissue origins was left open.
>
> Two readings are available. The partners may mark one inflamed state that happens to decompose into two correlated axes, in which case their tissue correlates should coincide. Alternatively they may index distinct tissue processes, in which case different features of the microenvironment should track each partner. Distinguishing these readings requires measurements outside the composition matrix that produced the module.
>
> Antigen presentation by malignant cells is one candidate. Malignant MHC-II expression has been linked to CD4⁺ infiltration, and in colorectal cancer malignant and myeloid interferon-stimulated and MHC-II programmes are organised together with chemokines and CXCL13⁺ T cells [1]. A second candidate is the multicellular tissue remodelling that accompanies hypoxia: SPP1⁺ macrophages, activated fibroblasts and tip-like endothelium expand together across tumour types, and this combination has repeatedly been associated with regulatory T-cell content. These two candidates are not alternatives to each other, and neither has been tested against the two partners separately while holding Tex fixed.
>
> Scale is the second difficulty. Associations between a malignant programme and a T-cell population can arise because the two occupy the same tissue region, because they occupy the same local neighbourhood, or because they interact. Patient-level correlations cannot separate these, and regional comparisons in mixed-resolution data cannot assign expression to a cell of origin. Studies of colorectal cancer using cell-resolved imaging have compared HLA-DR, helper and regulatory T cells, and antigen-presenting cells in tissue [ref: metastatic CRC multiplex imaging], so a further general association between HLA-DR and CD4⁺ composition would add little. What has not been established is whether such an association narrows to a local preference once the shared regional context is removed.
>
> Here we address both questions in colorectal cancer and across the atlas. We test each Tex edge conditional on the other partner, compare malignant MHC-II against the two partners under an increasing set of inflammation covariates, and ask whether the myeloid–stromal–endothelial remodelling axis distinguishes them in the same direction. We then follow the association down in spatial scale in a cell-resolved Xenium archive and check its direction in an imaging mass cytometry dataset from the same project. The two partners had different tissue correlates; the local signal did not survive restriction to the shared regional context.

**写作笔记**
- 第一段必须引 v3 并说清本文接的是哪一句，否则审稿人会问两篇的关系。
- 第三段的两个候选机制要并列、不要写成对立 —— 结果里它们各占解离的一侧。
- 第四段提前把「区域 vs 局部 vs 相互作用」三级区分摆出来，Fig. 6 的尺度衰减才有位置落。
- 末段不预告「证明了」，只预告做了什么、得到什么方向。

**待填引用**：v3 自引（bioRxiv DOI 待 v4 贴出后补）、Pelka 等 Cell 2021、转移性 CRC 多重成像研究（T4.17 第 05 节引的那篇，需补齐出处）、SPP1–缺氧泛癌研究（T4.10 review.md 第 7 条）、Bill 等 Science（CXCL9/SPP1 极化）。

---

## Discussion

> **Summary.** The two CD4⁺ partners of Tex, which do not co-vary with each other, had different tissue correlates. Malignant MHC-II tracked the helper partner and not the regulatory one, and the association was specific to the CXCL13-containing helper proxy among the CD4⁺ panels tested. A myeloid–stromal–endothelial remodelling axis tracked the regulatory partner and Tex but only weakly the helper partner. In cell-resolved tissue, helper-phenotype CD4⁺ cells had more chemokine-positive neighbours than regulatory cells at 30 µm, and this preference did not survive restriction to grid squares containing both populations. We therefore report a dissociation at the level of tissue correlates and a regional, not local, spatial association.
>
> **What the dissociation does and does not show.** The two sides come from different cohorts, estimators and adjustment sets: a partial-correlation difference in 72 patients conditioned on Tex, and within-source rank correlations in 649 sample units adjusted for a dissociation-stress factor. They are reported side by side and their effect sizes are not comparable. The dissociation therefore supports the claim that the partners have distinguishable tissue correlates; it does not support a claim that two pathways act independently, and we do not present it as a symmetric scheme. The weaker side carries the asymmetry: the helper partner's correlation with the remodelling axis was positive in only 30 of 50 sources and lost support after removal of low-depth T cells. Absence of support is not evidence of absence, and we do not read it as the helper partner being unrelated to remodelling. The dissociation also rests on one particular fit. In the malignancy-inclusive counterpart of the axis, the T/NK view loads FOXP3 and CXCL13 together with IL2RA and CTLA4, so that fit does not separate the partners at all; we therefore draw the partner comparison only from the fit in which the axis was defined, and the comparison should not be read as a property of the remodelling programme in general. In the breast tissue in which the axis was followed spatially, the T/NK compartment was also the weakest of the four lineages.
>
> **Attenuation under inflammation covariates.** On the coefficient scale the partner contrast fell from 0.602 (0.097–1.106) to 0.240 (−0.263–0.744) once interferon-stimulated genes, IFNG, MHC-I, immune content, tumour purity and the CXCR3 ligands were included. The covariates contributed unequally: adjusting for immune content and purity alone left the contrast unchanged at 0.608, the CXCR3 ligands alone reduced it to 0.388, and the interferon block reduced it furthest, to 0.305. Every rung beyond the composition covariates had an interval spanning zero. This is compatible with a shared inflammatory background accounting for the contrast. It is equally compatible with adjustment for variables that lie on the pathway from antigen presentation to CD4⁺ recruitment, with collinearity among covariates measured from the same pseudo-bulk, and with the size of the cohort; adding MHC-II raised the pooled leave-one-source relative error by 42.1%. These explanations are not separable in these data, and the mediation direction is not identified. We report the attenuation as part of the result rather than as a secondary analysis.
>
> **Regional co-occurrence rather than contact.** Every test at the contact scale failed to support a local preference — the matched-grid comparison overall, the same comparison within the fibroblast, myeloid and malignant denominators, and the CD74 neighbourhood — while every regional-scale test supported one. Malignant cells accounted for about half of the chemokine-positive cells in tumour centres, so the ligand field cannot be assigned to the malignant compartment. Mixed segmentation and transcript spillover remain possible contributors at the smallest scales, and the paired centre-versus-margin comparisons are between lesions of the same patient and do not license inference about progression in time. The protein data were concordant in direction but lost support once array batch was taken into account, and contain no CXCL13, so conventional CD4⁺ cells there cannot be read as the helper partner.
>
> **Relation to existing work.** The organisation of malignant and myeloid interferon and MHC-II programmes with chemokines and CXCL13⁺ T cells in colorectal cancer is established [1], as is the proximity of HLA-DR, helper and regulatory T cells, and antigen-presenting cells in cell-resolved imaging of this disease. We make no claim of priority for a general HLA-DR association. The increment here is the conditional separation of the two partners within the same patients, the opposing direction of their two tissue correlates, and the explicit scale at which the spatial association stops.
>
> **Limits of the remodelling axis.** The axis did not meet the pre-specified criteria at a 50-cell threshold and had the weakest statistical support of the three factors that passed in its pilot. Its spatial replication was partial: the two pre-specified requirements held together only in triple-negative breast cancer, the hypoxia gradient was absent in clear-cell renal carcinoma and the stromal co-variation was absent in melanoma. In the pan-cancer imaging survey a randomised matching control recovered a mean of 2.8 modules, so roughly three of the ten recurring modules may be incidental, and the hypoxia–lymphoid relationship was a post hoc check. No ligand–receptor chain was completed: endothelial CXCR2 was very rare, total endothelial FLT1 did not support a chain in the direction suggested by PGF, and local CD8⁺ exclusion was not confirmed. Hypoxia itself did not distinguish the two partners. The axis is reported as the tissue correlate of the regulatory partner, not as a mechanism.
>
> **Shared confounders.** Label transfer to the atlas was validated in six reference sources only, and predicted Treg fractions were about half of the curated values, so ranks rather than absolute fractions should be read. Dissociation stress was correlated with all three T-cell proportions; the dissociation survived adjustment for it on the atlas side, but the colorectal analyses have no equivalent adjustment, and this asymmetry is not resolved. Fine states were represented as continuous, non-exclusive proxies weighted by parent-class probability, and their accuracy was not validated; the precursor contrast was supported only after marker-dropped retraining. One contributing source overlaps the study that first described this tissue organisation, so the colorectal cohort is not an independent replication of that work; removing that source strengthened the partner contrast rather than weakening it, which bounds but does not remove the concern.
>
> **What would settle it.** Three measurements would discriminate the readings we cannot separate. First, an independent colorectal single-cell cohort would test the partner contrast where no source overlaps the originating study. Second, same-section measurement distinguishing epithelial from myeloid HLA-DR, with blinded pathological regions and cell assignment, would test whether the centre-to-margin shift in CD4⁺ composition remains associated with epithelial antigen presentation at matched interferon content and CD8⁺ state; a general HLA-DR association would not. Third, re-clustering the stromal and endothelial compartments would separate the composition and state contributions to the remodelling axis, which the present clustering resolution cannot. Functional evidence for antigen presentation driving CD4⁺ differentiation is not available from any of these and would require a different design.

**写作笔记**
- 第二段是整篇最该先发制人的地方：两侧口径不同必须自己说，别等审稿人指。
- 第三段的三种解释要并列，不要暗示哪个更可能 —— 数据不支持排序。
- 「What would settle it」三条都来自记录里已有的 next steps（T4.17 第 05 节的 2+6 分段、T5 未完成事项的基质/内皮再聚类），不是新编的。
- 整篇不出现：缺氧驱动、直接呈递、疗效预测、新亚群、四谱系模块。

---

## 与结果段的衔接检查

| Discussion 段落 | 对应结果 | 已核对 |
|---|---|---|
| Summary | Fig. 1–3、Fig. 6 | ✓ |
| 解离的边界 | Fig. 3，30/50、去低深度后 0.07 (P=0.08) | ✓ |
| 衰减 | Fig. 2b 系数标度六档 0.602 [0.097,1.106] → 0.608 → 0.305 → 0.388 → 0.308 → 0.240 [−0.263,0.744]；+42.1%；留一去 GSE178341 反而升至 0.781 | ✓ |
| 区域非接触 | Fig. 6 三类 matched 全塌、肿瘤约占配体阳性一半 | ✓ |
| 既有工作 | T4.17 第 05 节 | ✓ |
| 轴的限制 | Fig. 8 全部 + 门槛 50 (P=0.294) | ✓ |
| 共同混杂 | Fig. 4 precursor 仅重训获支持；标签迁移 Treg 约一半 | ✓ |
| 待解决 | T4.17 第 05 节、T5 未完成事项 | ✓ |
