# 5. Annotation

Goal: name cell types and subtypes across cancers in a way that another person can audit and undo.

The design follows Lodi et al. 2025 (per-cancer major types, then per-lineage pooling in two rounds), adapted to 70 sources. Everything below was run on 3.35M non-malignant cells.

## Order of work

```text
A. Per cancer type: cluster, name major types by hand
B. Per cancer type: identify organ-specific populations and set them aside
C. Pool each lineage across cancers
   round 1 (QC round): find and remove doublet-like and low-quality clusters
   round 2 (clean rebuild): recluster, name subtypes from evidence tables
   round 3 if pools were reassigned
D. Low-depth cells: label transfer, flagged as inferred
E. Multi-seed consensus: merge unstable labels, give every cell a stability value
```

Why not annotate the global clustering directly: the global object mixes lineages whose subtype structure needs different genes, and organ-specific populations distort cross-cancer pools.

## A and B: major types and organ-specific populations

- Cluster each cancer type separately and name clusters by hand from a small set of standard lineage markers. In the case study this was 27 cancer types and 642 clusters, with 51 manual overrides.
- Mast cells and dendritic cells tend to co-cluster with myeloid cells; separate them at higher resolution.
- Identify organ-specific populations inside the relevant cancer types only, and judge them per cluster by specific markers. Naming whole clusters by cancer type was too broad: specific markers supported only 5.6% to 28% of the cells first assigned to some of these pools.

| Population | Markers that had to be present | Kept | Returned to the main pool |
|---|---|---|---|
| Kupffer cells | TIMD4, CETP, MARCO, VCAM1 | 857 | 13,593 to myeloid |
| Liver sinusoidal endothelium | CLEC4G, CLEC4M, CLEC1B, FCN2 | 387 | 4,695 to endothelial |
| Alveolar macrophages | MARCO, FABP4, PPARG, INHBA | 8,048 | 51,381 to myeloid |
| Microglia | P2RY12 and TMEM119 both at 0.35 detection or more, TGFBI and MRC1 not high | 24,106 plus 12,361 low-depth | 8,798 to myeloid |

- Do not subtype epithelial cells or fibroblasts across cancers by default. Label non-malignant epithelium by organ within its cancer type. Cross-cancer fibroblast subtypes are an extension that needs its own decision.

## C: per-lineage rounds

Pools used: T/NK, B/plasma, myeloid, stromal, endothelial, plus the small organ-specific pools.

| Step | Round 1 | Rounds 2 and 3 |
|---|---|---|
| HVGs | 2,000, `seurat_v3` by source; exclude MT, ribosomal, MALAT1, haemoglobin, IG V and TCR V genes | 3,000 |
| State regression | Score cell cycle, interferon, stress and hypoxia gene sets; take OLS residuals. Which states are regressed depends on the lineage | Same |
| PCA | Scale with clipping at 10, 50 PCs | Same |
| Number of PCs | Elbow, floor 15 | Elbow, floor 30 |
| Batch correction | Harmony by source, theta 2, lambda 1 | Same |
| Clustering | 15-NN, Leiden at 0.3 to 1.5 | Leiden at 0.3 to 3 |
| Differential expression | Wilcoxon, at most 2,000 cells per cluster | Same |

The elbow rule landed on its floor in every pool in both rounds, so it carried no information here. Choose the number of PCs deliberately and say how.

### Decisions per cluster

Fix the rules before reviewing, apply the same rules to every pool, and write one row per cluster with the action and the reason.

| Action | Rule |
|---|---|
| keep | Clear identity markers of the lineage |
| keep as state | Driven by a state programme (proliferation, interferon, heat shock, immediate early, metallothionein, hypoxia). Record the state; do not call it a subtype |
| keep, low depth | Low depth, no markers, normal mitochondrial and contamination values. Goes to label transfer |
| keep, source restricted | From one or two sources but not one sample |
| keep, sample specific | One sample contributes 70% or more. Counts in the lineage total; not a pan-cancer subtype |
| remove, doublet-like | Markers of another lineage and a cluster doublet z-score of 1.5 or more |
| remove, low quality | High mitochondrial fraction relative to the pool, or only long nuclear transcripts, with no identity programme |
| set aside | Other-lineage genes without doublet evidence, or suspected residual tumour |
| move to another pool | Identity belongs elsewhere |

Keep the original pool, cluster, label and action for every cell so each step can be reverted.

Scale of removal in the case study: round 1 removed 102,770 doublet-like and 8,833 low-quality cells from 2.81M and set aside 20,893; round 2 removed a further 14,595.

### Naming from evidence tables

- Build a marker registry: modules with a literature source per module, grouped as parent, branch, state and boundary markers, including contrast markers that separate neighbouring types. The case study used 179 modules and 651 genes.
- For each cluster, report every candidate identity with its supporting and contradicting markers. Do not let a script pick a winner.
- Compute detection only among cells whose source measured the gene.
- Name at the main resolution; add rare subtypes from a higher resolution and mark them as candidates.
- Use conservative names where the data cannot separate types. Examples met: gamma-delta T cells could not be separated from NK cells once TCR V genes were excluded from features; CXCR5 detection was 0.14 or lower everywhere, so follicular helper cells were only named as CXCL13+ Tfh/Tph-like; SLC4A10 detection was too low to call MAIT cells alone.

### Checking batch mixing per pool

Compute LISI on a random 200,000 cells per pool. Source LISI medians rose from 1.2 to 2.6 on PCA to 4.9 to 7.7 after Harmony. The stromal pool was lowest (4.86), consistent with its many sample-specific clusters. The B/plasma pool was not worse than the others, so switching method for B cells was not needed here.

## D: low-depth cells

About a fifth of cells in the lineage pools were flagged low depth (553,641 in round 1) and formed marker-less clusters again in round 2. Options are to drop them, or to keep them in lineage totals and infer a subtype.

Label transfer used in the case study:

| Item | Setting |
|---|---|
| Query | Cells flagged low depth |
| Reference | Same-pool cells in kept identity clusters without a low-depth flag. No state, source-restricted or sample-specific clusters |
| Space | The pool's Harmony embedding |
| Vote | 30 nearest reference cells, inverse-distance weights; confidence is the winning label's weight share |
| Call | Confidence of 0.6 or more is transferred; otherwise unresolved |
| Validation | Hold out the lowest-depth 10% of each reference label |

Results: 9.5% to 21.6% of query cells stayed unresolved; held-out macro accuracy was 0.89 to 0.92. Held-out cells are still deeper than real query cells, so this accuracy is an upper bound.

Keep inferred labels out of the main subtype proportions and use them for sensitivity analysis only.

A bug worth knowing: the first run read the label column by position and picked up the pool name, which gave a validation accuracy of exactly 1.0. Read columns by name, and treat a perfect score as a warning.

## E: clustering stability and consensus

Finding: at resolution 1, changing only the Leiden seed changed the subtype label of about 30% of cells (label agreement 0.68 to 0.70 in the endothelial and stromal pools). Recomputing with the same seed gave 0.93 to 0.95, so the neighbour graph itself adds some randomness. Harmony settings were not the cause.

Consensus procedure, with thresholds fixed before looking at results:

1. Run 10 seeds per pool, recomputing neighbours and Leiden each time.
2. Map each seed's clusters to the majority reviewed label.
3. For each pair of labels, compute the fraction of cell-seed records that swap, averaged over both directions. Merge labels at 0.25 or more, transitively.
4. A cell's stability is the frequency of its modal merged label across seeds. Stable means 0.7 or more.
5. Unstable cells count in lineage totals, not in main subtype proportions.

This rule can merge an identity label with a state or low-depth label. Keep such merges as diagnostics and do not accept them as subtypes. A resolution-1 consensus does not validate a split found only at higher resolution.

## Downstream abundance thresholds

From the same published design: use samples with more than 500 cells; require at least 20 T cells or macrophages/monocytes and at least 10 B, dendritic or endothelial cells before computing subtype fractions within that lineage; use the parent lineage as denominator.

## Reference-based annotation

Automated labels (CellTypist, SingleR, scANVI transfer) are useful as an extra evidence column per cluster. In a pan-cancer atlas they are not a substitute for the rounds above: references are closed-world, and tumour-specific states and organ-specific populations are often missing from them.
