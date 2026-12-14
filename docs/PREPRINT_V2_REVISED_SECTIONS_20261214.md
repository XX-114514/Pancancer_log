# 预印本 v2 改稿：受影响段落的逐段替换文本（2026-12-14）

性质：**改稿草案**。针对 `PanCancer_preprint_v1_en.md`（400 行，2026-11-27，已投 bioRxiv v1）。
下面每一条给出 **OLD**（原文，便于定位）与 **NEW**（替换文本），以及一行改动理由。
数值全部引自：[单一图谱发现](../runs/20261214_atlas_only_tex_module_discovery_v1.md)、
[标签一致性](../runs/20261214_r4_vs_manuscript_tex_labels_v1.md)、
[ICI 四参数化重跑](../inventories/analysis/2026-12-13/ici_atlas_v2_tex_clr_v1/README.md)、
改写方案 [MODULE_STORY_REWRITE_20261214.md](MODULE_STORY_REWRITE_20261214.md)。

## 已应用（2026-12-14）

**作者决定：暂不纳入 ICI 图谱 v2；标题一并修改。** 据此已把下列替换**写入稿件文件本身**
（`01_preprint_v1_20261127/PanCancer_preprint_v1_en.md`，400 → 435 行，23 处 diff hunk；
原文备份为同目录 `PanCancer_preprint_v1_en.md.bak_20261214`）。

与本草案初稿的差异，均因"不纳入 ICI"：

- **第 10 条（独立 ICI 释放的重复）整段未写入**，已删。
- 第 1、2、11 条中引用 ICI 数字的从句删去（`0.305 → 0.431`、`0.187`、"两个独立对象"等）；
  结论不变，支撑改为单一释放一侧。
- 第 9 条加一句："We have not recomputed the curated immune-atlas edges under a closure-free
  parameterisation, so the comparison rests on the 44-identity release." —— 不纳入 ICI 后，
  去闭合的证据只在 44 身份释放一侧，必须明写。
- 第 12 条"The Tex anchor"一条删去 ICI 的 0.52 / 0.44 召回，改以"capture/threshold 受限时 Tex 归属会动"表述。
- 第 15 条方法小节删去 "Independent release" 一条，参数化由四种缩为两种（室内比例、T/NK 全体 CLR），
  并新增 "Sensitivity designs" 一条。

另外两处本草案未列、实际一并改了的：

- **标题与版本行**：标题加 "from source and annotation to compositional parameterisation"；
  副标题改为 version 2，并指向 Discussion 的 "A correction to version 1"。
- **Fig. 6 图注**：标题改为 "A CXCL13 axis…"，(a)(c)(d) 注明参数化，新增 (f)(g) 两条占位（标 `[NEW — to be drawn]`）。
- **Table 3 表注**：改为 "…under compartment fractions"，写明 ρ Treg–Tph 一列受共用分母影响、
  不可读作独立性证据，并留 `[AUTHOR CHECK]` 要求补一列去闭合值或声明未算。

仍待决定：参数化的主/次顺序（现按去闭合为主；若反过来则撤回不成立）。

---

## 1. Abstract — 模块结论那一条（第 32–35 行）

**OLD**
> - *Tex-centred T-cell module.* Exhausted, tumour-reactive CD8⁺ T cells (Tex) co-vary with two CD4⁺ partners — FOXP3⁺ regulatory T cells (Treg) and CXCL13⁺ peripheral-helper-like cells (Tph) — that do not co-vary with each other.
>   - It appears in curated re-annotation of 276,787 T cells and in the independently built 44-identity view.
>   - It was retained after removal of any contributing source and re-discovered de novo in two cohorts not used for discovery (pooled patient-level ρ 0.53, 95% CI 0.17–0.76).
>   - It was absent from adjacent normal lung.

**NEW**
> - *A CXCL13 axis among tumour T cells.* Exhausted, tumour-reactive CD8⁺ T cells (Tex) co-vary with CXCL13⁺ peripheral-helper-like CD4⁺ cells (Tph) across tumours. FOXP3⁺ regulatory T cells (Treg) are a third member of the same axis, but a weaker one whose strength depends on how compositions are parameterised.
>   - The axis is recovered de novo from a single frozen release: unsupervised clustering of 12 T/NK identity frequencies over 579 sample units from 50 sources and 22 cancer types, with no external cohort, places Tex, Treg and Tph in one cluster (source-level bootstrap co-clustering 0.978–1.000) separate from memory and effector controls.
>   - Within that release, Tex–Tph is the robust edge (r 0.236, permutation P<10⁻⁴; retained after removal of any source and after adjustment for sequencing depth, malignant fraction and cancer type), whereas Tex–Treg (0.136) is indistinguishable from a background CD8⁺ control edge (0.148).
>   - *We correct our earlier reading.* The two CD4⁺ partners are **not** mutually independent. Their apparent independence is a closure artefact of dividing both by the same CD4⁺ denominator: once compositions are expressed as centred log-ratios, Treg and Tph are positively correlated (r 0.369; partial r given Tex 0.350, 95% CI 0.234–0.459), and the same reversal occurs in an independent immunotherapy release (0.305 → 0.431).
>   - The coupling was absent from adjacent normal lung.

*理由：* "互不共变"被否定；同时把主证据从多队列拼接改为单一冻结对象。

---

## 2. Abstract — Conclusion（第 38 行）

**OLD**
> **Conclusion.** Module discovery from atlas composition is strongly conditioned by source, capture, annotation and algorithmic defaults. With these controlled, a Tex-centred module with independent regulatory and helper partners recurs across releases and cohorts. We release the atlas registry, audit and code, and pre-register the next tests.

**NEW**
> **Conclusion.** Module discovery from atlas composition is strongly conditioned by source, capture, annotation, algorithmic defaults — and, we now add, by the compositional parameterisation itself, which can invert the sign of a within-compartment edge. With these controlled, a CXCL13 axis linking exhausted CD8⁺ and CXCL13⁺ helper-like CD4⁺ cells recurs within a single release and in an independent one, while the regulatory arm is weaker than we previously reported. We release the atlas registry, audit and code, and pre-register the next tests.

*理由：* 把"参数化"升格为与来源、捕获、注释并列的第五个审计因子——这正是本次改稿的方法学增量。

---

## 3. Introduction（第 58–63 行）

**OLD**
> - a vascular endothelial–pericyte module, which serves as a positive control because its adjacency is anatomically established;
> - a T-cell module centred on exhausted CD8⁺ T cells, whose two CD4⁺ partners turn out to be independent of each other.
>
> Clinical and spatial tests of the second module are pre-registered rather than claimed.

**NEW**
> - a vascular endothelial–pericyte module, which serves as a positive control because its adjacency is anatomically established;
> - a T-cell axis centred on exhausted CD8⁺ T cells and CXCL13⁺ helper-like CD4⁺ cells, with regulatory T cells as a weaker third member.
>
> The second of these also illustrates a dependency we had not audited in the first version of this work: within-compartment proportions impose a closure between states that share a denominator, and that closure, not biology, produced the apparent independence of the two CD4⁺ partners we reported earlier. We therefore report every T-cell edge under more than one parameterisation. Clinical and spatial tests of the axis are pre-registered rather than claimed.

*理由：* 把改写的原因写在引言里，而不是埋在讨论里；审稿人自己做 CLR 时会立刻看到这个翻转。

---

## 4. Results §4 — 网络子结构（第 123 行）

**OLD**
> - *A stable T-cell network substructure.* In the global network, the Tex node was linked to both the Treg node and the CXCL13⁺ Tfh-like CD4⁺ node, and all three were linked to CD56^bright^ NK cells. There was no Treg–CXCL13⁺ CD4⁺ edge (Fig. 6d). The three T-cell nodes were all members in 7 of 15 modules.

**NEW**
> - *A T-cell network substructure, and its dependence on parameterisation.* Under the published configuration, which uses lineage-internal frequencies, the Tex node was linked to both the Treg node and the CXCL13⁺ Tfh-like CD4⁺ node, all three were linked to CD56^bright^ NK cells, and no Treg–CXCL13⁺ CD4⁺ edge was present (Fig. 6d). The three T-cell nodes were all members in 7 of 15 modules. The absence of the Treg–CXCL13⁺ CD4⁺ edge is specific to this parameterisation (Section 6, "Compositional parameterisation"). Consistent with the closure-free analysis, the factorisation itself does not place the three nodes equally: the top-loading module of both Tex and CXCL13⁺ CD4⁺ cells is CM02 (normalised loadings 0.40 and 0.58), whereas Treg loads highest on CM05 (0.32) and CM13 (0.26) and is not a CM02 member.

*理由：* 现成的 K15 载荷本来就与去闭合结论同向，这是文中已有数据，直接用。

---

## 5. Results §6 — 小节标题（第 135 行）

**OLD**
> ### 6. A T-cell module centred on exhausted CD8⁺ T cells with two independent CD4⁺ partners

**NEW**
> ### 6. A CXCL13 axis linking exhausted CD8⁺ and helper-like CD4⁺ T cells, recovered from a single release

---

## 6. Results §6 — 新增小节：单一图谱的 de novo 重新发现（插在"Curated re-annotation"之前）

**NEW（全新段落）**
> **De novo recovery from one frozen release.** The analysis below originally drew on three different objects — a curated re-annotation of 276,787 T cells, the 44-identity view, and separate immunotherapy cohorts. To remove that dependency we repeated the discovery inside a single frozen object, the 44-identity release, using only its 12 T/NK identity frequencies and no external data.
>
> - *Units.* 579 sample units from 50 sources and 22 cancer types, requiring ≥200 T/NK cells per unit with ≥100 CD4⁺ and ≥100 CD8⁺, and ≥5 qualifying units per source. All sources in this release pass the lineage-sorting gate.
> - *Transform.* Centred log-ratios over the 12 identities (pseudocount 0.5), then within-source centring of each coordinate.
> - *Unsupervised result.* Without supplying any role labels, average-linkage clustering of the identity correlation matrix placed Tex, Treg and CXCL13⁺ CD4⁺ cells in one cluster at every cut from three to five clusters, with both pre-specified background controls (GZMK⁺ effector-memory CD8⁺ and IL7R⁺ memory CD4⁺) outside it. Source-level bootstrap co-clustering was 0.978 for Tex–Treg, 0.978 for Tex–Tph and 1.000 for Treg–Tph. The cluster also contained the two proliferating T identities, so it is an axis rather than a clean triplet.
> - *Where it fails.* Restricting to whole-tissue captures (268 units, 21 sources) moved Tex out of the cluster at four and five clusters, where it joined GZMK⁺ effector-memory CD8⁺ cells instead; doubling the cell thresholds (364 units, 35 sources) did the same at five clusters. Treg and Tph stayed together in every design. The unstable element is therefore the attachment of Tex, not the CD4⁺ pair.
> - *Label comparability.* The identities used here track the curated states: across the 45 units covered by both annotations, unit-level fractions agree at ρ 0.863 (Tex), 0.745 (Treg) and 0.912 (Tph). Rank agreement does not imply identical cell sets — the release's Tex identity is about twice as large a share of CD8⁺ cells as the curated state (median 0.360 versus 0.187) — so we use the release for covariation and the curated states for any statement about absolute fractions.

*理由：* 这一段就是"去掉多队列拼接"的正面交代，也是整篇最重要的新增。

---

## 7. Results §6 — "Patient-level coupling" 段（第 143–148 行）

保留原文，但在该段**结尾加一句**，并在小节内新增下一条（第 8 条）。

**在第 148 行末尾加：**
> These correlations were computed with lineage-internal denominators, which avoid the closure of whole-T proportions but impose a closure within each compartment; the next paragraph reports what happens when that second closure is removed.

*理由：* 原文第 143 行把"室内分母"写成了避免闭合的做法，必须就地说明它只换掉了一种闭合。

---

## 8. Results §6 — 新增小节：成分参数化（插在"Patient-level coupling"之后）

**NEW（全新段落）**
> **Compositional parameterisation.** Treg and Tph are both expressed as fractions of the same CD4⁺ compartment. Because compartment-internal fractions sum to one, an increase in the larger state mechanically depresses the smaller one — Treg is about 29% of CD4⁺ cells in this release and Tph about 8% — so a positive covariation can appear as independence. Holding the units, the identities and the statistics fixed and changing only the parameterisation shows this directly (579 units; Pearson r):
>
> | pair | compartment fractions | compartment fractions, source-centred | centred log-ratio | centred log-ratio, source-centred |
> |---|---:|---:|---:|---:|
> | Tex – Tph | 0.434 | 0.403 | 0.205 | 0.236 |
> | Tex – Treg | 0.409 | 0.353 | 0.183 | 0.136 |
> | **Treg – Tph** | **0.164** | **0.047** | **0.500** | **0.369** |
>
> Spearman correlations behave the same way (Treg–Tph 0.299, 0.126, 0.426, 0.299). Under compartment fractions the structure is the one we reported in version 1: Tex in the centre, each CD4⁺ partner correlated with it and the two partners apparently unrelated. Under centred log-ratios the structure changes: Treg and Tph are the most strongly correlated pair, Tex is attached mainly through Tph, and Tex–Treg falls to the level of the background control edge (Tex–GZMK⁺ effector-memory CD8⁺, 0.148). The partial correlation of Treg and Tph given Tex is 0.350 (95% bootstrap CI 0.234–0.459), so their covariation is not mediated by Tex. Correlations between source means are 0.45–0.50 for all three pairs, so a further part of the uncorrected association is between-study rather than within-study.
>
> We do not claim that one parameterisation is more truthful than another, and no priority between them was pre-registered in version 1. We report both throughout, and we treat the closure-free parameterisation as primary because the specific claim at issue — that two states sharing a denominator do not co-vary — is the claim such a denominator is least able to support.

*理由：* 这段是整篇改稿的技术核心，必须自带数字和自我限定。

---

## 9. Results §6 — "Network structure" 段（第 161 行）

**OLD**
> **Network structure.** Source-adjusted edges linked Treg to Tex (r 0.38–0.43 in discovery; 0.56 in replication) and Tph to Tex (0.37–0.43; 0.62), whereas Treg and Tph were uncorrelated (−0.03 to 0.16; Fig. 6c). The same configuration — Tex linked to Treg and to CXCL13⁺ CD4⁺ cells, with no Treg–CXCL13⁺ CD4⁺ edge — was present in the global network of the separately built 44-identity view (Fig. 6d). That view differs from the immune atlas in sources, integration and annotation. The two releases share three accessions [AUTHOR CHECK: list].

**NEW**
> **Network structure.** Under compartment fractions, source-adjusted edges linked Treg to Tex (r 0.38–0.43 in discovery; 0.56 in replication) and Tph to Tex (0.37–0.43; 0.62), and Treg and Tph were uncorrelated (−0.03 to 0.16; Fig. 6c); the same configuration was present in the global network of the separately built 44-identity view (Fig. 6d), which differs from the immune atlas in sources, integration and annotation. The two releases share three accessions [AUTHOR CHECK: list]. Under the closure-free parameterisation the ordering of the three edges is the same in both releases and differs from the above: Tex–Tph is strongest, Treg–Tph next, and Tex–Treg weakest and at background level. We therefore describe the structure as one axis with a weaker regulatory member rather than a hub with two symmetric arms.

*理由：* 保留原观察（它在那个参数化下是真的），但明确它只在那个参数化下成立。

---

## 10. Results §6 — 新增：独立 ICI 释放的重复（插在"Treatment (exploratory)"之前）

**NEW（全新段落；仅当 ICI 图谱 v2 写进本文时使用）**
> **Replication in an independent immunotherapy release.** We repeated the three edges in a separately assembled immunotherapy single-cell release (393 units, 258 patients, 12 sources, 36 T/NK fine labels), which shares no annotation pipeline with the 44-identity view, under four parameterisations (compartment fractions; compartment-internal centred log-ratios; centred log-ratios over all T/NK labels; log density over all admitted cells). With compositions closed over T/NK rather than within a compartment, Tex–Tph was 0.493 (BH q 10⁻⁴) against a background CD8⁺ control edge of −0.031 (q 1.00), Treg–Tph was 0.431 (q 10⁻⁴), and Tex–Treg was 0.187 (q 0.003), with the GZMK⁺ pre-exhausted arm not supported (0.114, q 0.245). No E1 edge changed sign on leave-one-source-out in any parameterisation. Under log density, where an overall infiltration component makes most pairs positive, Tex–Tph (0.590) remained more than twice the control edge (0.236), so the axis is not a by-product of T-cell infiltration. Treg–Tph strengthened monotonically as closure was removed (0.305 → 0.323 → 0.431 → 0.520), reproducing the reversal seen in the atlas.

*理由：* 两个对象、两套注释、两种独立实现给出同一排序，这是改写最强的支撑。

---

## 11. Discussion — 两条"refine"与独立性主张（第 195–200 行）

**OLD**
> 1. The structure is centred on Tex rather than on a regulatory–cytotoxic pair. The "cytotoxic" partner in earlier marker-named analyses was an exhausted, CXCL13⁺, tissue-resident-like state.
> 2. The CD4⁺ accompaniment of Tex splits into two axes that vary independently across tumours: FOXP3⁺ Treg and CXCL13⁺ Tph.
>
> The same configuration appeared in two separately built releases, survived removal of any source, was re-discovered in two cohorts not used for discovery, and was absent from adjacent normal lung. The independence of the two CD4⁺ partners suggests that suppressive and helper responses to a tumour-reactive CD8⁺ compartment are set separately in each tumour.

**NEW**
> 1. The structure is centred on Tex rather than on a regulatory–cytotoxic pair. The "cytotoxic" partner in earlier marker-named analyses was an exhausted, CXCL13⁺, tissue-resident-like state.
> 2. The CD4⁺ accompaniment is dominated by CXCL13⁺ helper-like cells. Tex–Tph is the edge that survives every control we applied — source removal, depth, malignant fraction, cancer type, cell-number thresholds and all four parameterisations, in two separately built releases. The regulatory arm is weaker: in closure-free parameterisations Tex–Treg falls to 0.136 in the atlas, where it is indistinguishable from a background CD8⁺ control edge, and to 0.187 in the immunotherapy release, where its pre-exhausted variant is not supported at all. A substantial part of the Tex–Treg association we reported in version 1 reflects the relative size of the CD4⁺ and CD8⁺ compartments rather than covariation of Treg with Tex.
>
> The axis appeared in two separately built releases, survived removal of any source, was recovered de novo within a single release without external cohorts, and was absent from adjacent normal lung.
>
> **A correction to version 1.** We previously described the two CD4⁺ partners as varying independently, and interpreted that independence as suppressive and helper responses being set separately in each tumour. That interpretation is withdrawn. The independence was a property of the parameterisation: Treg and Tph share the CD4⁺ denominator, and when compositions are expressed without that closure they are positively correlated in both releases (0.369 and 0.431), with a partial correlation given Tex of 0.350 (95% CI 0.234–0.459). We note that the design decision responsible was itself taken to avoid a different closure — that of whole-T proportions — which is a reminder that in compositional data a denominator choice cannot be neutral, only explicit.

*理由：* 明写撤回，并点出"为避开一种闭合而引入另一种闭合"这一教训，这对方法学读者是有价值的部分。

---

## 12. Discussion — 局限（第 204–208 行）

**在该列表中新增两条，并改一条：**

**NEW（新增）**
> - *Compositional parameterisation.* No priority among parameterisations was pre-registered in version 1, and the three T-cell edges change magnitude, and in one case sign, across them. We report all of them; readers should treat any single number as conditional on its denominator.
> - *The Tex anchor.* The release identity used for Tex is broader than the curated state (median 0.360 versus 0.187 of CD8⁺ cells), and in the independent release the CD8_Tex / CD8_Tex_GZMK boundary is recovered at only 0.52 / 0.44 on a converged embedding. Differences between terminally exhausted and pre-exhausted anchors, including the weakness of the regulatory arm in the pre-exhausted variant, await a continuous exhaustion score.

**改 Annotation 那一条（第 205 行）**

**OLD**
> - *Annotation.* Annotation is manual at cluster level. The Tph state has not been confirmed by TCR clonotype or protein data. R4 identities include lower-confidence tier-C1 assignments.

**NEW**
> - *Annotation.* Annotation is manual at cluster level. The Tph state has not been confirmed by TCR clonotype or protein data, and CXCR5 detection is ≤0.14 in every T/NK cluster of the 44-identity release, so Tfh and Tph cannot be separated there; we use "CXCL13⁺ helper-like" for the identity and reserve "Tph" for the curated state. R4 identities include lower-confidence tier-C1 assignments.

---

## 13. Discussion — 预登记的后续检验（第 212–213 行）

**OLD**
> 1. In paired pre-/on-treatment single-cell cohorts with response labels, the Tex–Tph coupling is maintained and the Tex–Treg coupling weakens after checkpoint blockade. *Falsified if* the Tex–Treg change interval excludes a decrease in two cohorts.
> 2. In tissue imaging with CD3, FOXP3, CD8, PD-1/TIM-3 and CXCL13, Treg and Tph occupy distinct Tex-adjacent neighbourhoods. *Falsified if* their Tex-neighbourhood enrichments are indistinguishable from a composition-preserving null.

**NEW**
> 1. In paired pre-/on-treatment single-cell cohorts with response labels, the Tex–Tph coupling is maintained after checkpoint blockade under a parameterisation fixed in advance. *Falsified if* the coupling interval excludes an increase or no change in two cohorts. The companion prediction for Tex–Treg is withdrawn: the edge is too weak in closure-free parameterisations to support a directional test.
> 2. In tissue imaging with CD3, FOXP3, CD8, PD-1/TIM-3 and CXCL13, Tex-adjacent neighbourhoods are enriched for CXCL13⁺ helper-like cells above a composition-preserving null. *Falsified if* the enrichment is indistinguishable from that null. We no longer predict that Treg and Tph occupy *distinct* neighbourhoods, since they co-vary at the sample level; a first test in triple-negative breast cancer imaging did not support local enrichment of either at 30 µm, while the whole-tumour covariation was reproduced.

*理由：* 第 1、2 条的原始措辞都以"两臂独立"为前提，前提撤回后必须重写；第 2 条还要吸收阶段 2 的阴性结果。

---

## 14. Methods — "Patient-level coupling" 条（第 271 行）

**OLD**
> - **Coupling statistics.** Treg/CD4 and Tex/CD8 per patient (per unit for one source without verified patient keys), requiring ≥50 CD4⁺ and ≥50 CD8⁺ curated cells. Spearman correlation within each source and stratum. …

**NEW（在该条末尾加）**
> … Because Treg and Tph share the CD4⁺ denominator, all three T-cell edges were additionally computed under the parameterisations described in "Compositional parameterisation"; the compartment-fraction results are reported for continuity with version 1 and the closure-free results as primary.

---

## 15. Methods — 新增小节（建议放在 "Patient-level coupling and CoVarNet re-discovery" 之后）

**NEW（全新小节）**
> ### Compositional parameterisation
>
> - **Parameterisations.** (i) compartment fractions, n_state / n_compartment; (ii) centred log-ratios within a compartment; (iii) centred log-ratios over all T/NK identities of a unit, so that CD4⁺ and CD8⁺ identities share one geometry; (iv) log density, n_state / all admitted cells of the unit. A pseudocount of 0.5 was added before closure, identically for all parameterisations.
> - **Atlas analysis.** 12 T/NK identities of the 44-identity release; units with ≥200 T/NK, ≥100 CD4⁺ and ≥100 CD8⁺ cells; sources with ≥5 qualifying units. Each log-ratio coordinate was centred within source. Average-linkage hierarchical clustering on 1 − r, cut at three to five clusters; 1,000 bootstrap resamples over sources for co-clustering frequencies. Edge inference by within-source permutation (10,000 permutations; 2,000 for leave-one-source-out), seed fixed in advance. Partial correlations were taken on the same centred coordinates; the confidence interval for the Treg–Tph partial correlation is a 1,000-replicate source-level bootstrap percentile interval. Only permutation P values and bootstrap intervals are interpreted; model standard errors are not.
> - **Pre-registration.** The unit admission rule, the transform, the clustering criterion, the three edges, the two background control edges, the effect-size and P thresholds and the equivalence rule for the Treg–Tph claim were recorded before any correlation, clustering or factor was computed. The parameterisation comparison is a post-hoc diagnostic and is labelled as such.
> - **Independent release.** The immunotherapy release analysis used the same four parameterisations with within-source normal scores, pooled Pearson correlation, patient-block permutation (10,000; 2,000 for leave-one-out) and BH correction within family.

---

## 16. 图表清单的影响（需要作者确认，不属于正文文字）

| 图/表 | 受影响点 | 建议 |
|---|---|---|
| Fig. 6c | 以"Treg 与 Tph 不相关"为论点 | 改为两参数化并列的双栏图；或保留并在图注写明参数化 |
| Fig. 6d | 44 身份视图里"无 Treg–Tph 边" | 同上；另可加 K15 载荷（Tex、Tph 同在 CM02）作为对照面板 |
| Fig. 6a,b | 室内比例下的耦联与 CoVarNet 重发现 | 可保留，图注注明参数化 |
| Table 3 | 分层耦联 | 加一列去闭合参数化下的同一统计量 |
| **新增 Fig. 6f（建议）** | 参数化比较（第 8 条那张表） | 三对 × 四参数化的点图，是本次改稿最该有的一张新图 |
| **新增 Fig. 6g（建议）** | 单一释放的 de novo 聚类与自助共簇 | 树状图 + 共簇频率 |

---

## 仍待作者处理

1. **参数化的主/次顺序**（唯一仍未定的大项）。现稿以去闭合为主、室内比例为次。若反过来，
   第 8、9、11、14 条的措辞要反向，而且"撤回独立性"这一条无法成立——独立性只在室内比例下出现。
   建议维持现状，理由在第 8 条末段。
2. **两处 `[AUTHOR CHECK]`：** 原有的"两个释放共享的三个 accession"；新增的 Table 3 去闭合列
   （补一列，或声明未对 curated states 计算）。
3. **两张新图要画：** Fig. 6f（三对 × 四种参数化的点图）、Fig. 6g（de novo 聚类树 + 自助共簇频率）。
   稿件里已留占位与说明，`make_figs.py` 未改动。
4. **docx 未重新生成。** 同目录有 `md2docx.py`；是否重出 docx 与中文版由作者决定。
5. **ICI 图谱 v2 的那段替换文本仍保留在本文件第 10 条**，等该释放可以写进论文时可直接取用。
