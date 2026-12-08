# 3. QC, ambient RNA and malignant cells

Goal: put every source through the same cell-level processing, then split malignant from non-malignant cells with one procedure for all sources.

## Per-sample QC

Apply thresholds per sample, never on the pooled atlas. Rules used in the case study for newly ingested sources:

| Step | Rule |
|---|---|
| Floor | At least 200 detected genes and at least 500 UMI |
| Mitochondrial | Per sample: `pct_mt <= min(25, max(15, median + 3 MAD))`, computed on floor-passing cells |
| Doublets | Scrublet per sample on cells passing the two rules above; predicted doublets removed |
| Small samples | Drop a sample with fewer than 100 cells after QC |

Cells that arrive already filtered by their authors keep the inherited QC, and `qc_flag` records which path each cell took. A missing unified QC field does not mean the cell was unprocessed.

Cancer types differ. A published pan-cancer design (Lodi et al. 2025) uses a looser mitochondrial cut-off for liver cancer and tighter ones for head and neck and early breast cancer. If you use one rule for all, check the per-cancer pass rates.

Keep a doublet score for every cell even after removal. It is used again as cluster-level evidence during annotation.

## Ambient RNA: one method for all sources

Sources differ in whether their authors corrected ambient RNA. Run the same correction on every source and keep both layers.

Case-study procedure (decontX from celda, run per unit):

1. Per unit, a quick clustering to supply labels: `normalize_total(1e4)`, `log1p`, 2,000 HVGs, 30 PCs, 15-NN, Leiden 1.0. A unit with fewer than 2 clusters gets a 2-way k-means on the PCs.
2. `decontX()` on that unit's counts with those labels. No global pools, fixed contaminant gene lists or forced priors.
3. Store corrected counts, raw counts, `decontX_contamination` and a status per cell. Do not remove cells in this step.
4. At integration, drop cells with estimated contamination of 0.5 or more.

Outcome: about 5.07M cells before the contamination filter and 4.72M after; among kept cells the median contamination was 3.7% and the 90th percentile 25.6%.

Correction does not remove the problem. During annotation, hepatocyte, surfactant and similar transcripts were still detected in most clusters of the liver and lung macrophage pools. Treat detection rates as relative between clusters, and require several specific markers together before naming a tissue-specific population.

Process each source as its own task, write to a temporary file and rename on success, and skip sources whose output already exists. That makes reruns safe.

## Malignant-cell separation

Why it comes before the final integration: in the all-cell embedding, the median same-source neighbour fraction was 0.43 for epithelial, 0.83 for melanocytic and 0.67 for glial regions, against an expectation of about 0.02 to 0.04 under random mixing. Those regions are mostly malignant cells separating by patient.

Use one procedure for every source. Inherited malignancy calls made with different tools are not comparable.

| Step | Case-study implementation |
|---|---|
| Quick clustering per unit | Raw counts, `normalize_total(1e4)`, `log1p`, 2,000 HVGs, 30 PCs, 15-NN, Leiden 1.0 |
| Lineage of each cluster | Immune by PTPRC. Stromal by the maximum of fibroblast (COL1A1, COL1A2, DCN), endothelial (PECAM1, VWF) and pericyte (RGS5) means. Everything else is a candidate |
| Classifier | scATOMIC on all cells of the unit. An immune or stromal cluster called tumour in at least 50% of cells becomes a candidate and is not used as CNV reference |
| CNV reference | Remaining immune and stromal cells of the unit. If fewer than 200, borrow immune and stromal cells from other units of the same source up to 400, and flag the unit |
| CNV run | inferCNV, cutoff 0.1, denoise on, HMM off. A quarter of the reference pool (at most 500) is held out and scored as control cells |
| CNV metrics | Score: mean squared deviation of the denoised profile from 1. Correlation: with the mean profile of the unit's top 5% scoring cells |
| CNV call | Thresholds are the 99th percentile of the control cells. A candidate cluster is CNV positive if its median score or median correlation exceeds the threshold |
| Consensus | Immune or stromal lineage: non-malignant. Candidate with classifier tumour and CNV positive: malignant. Candidate with classifier normal and CNV negative: non-malignant. Disagreement or CNV not assessable: uncertain |

Result on 4.72M cells: 1,214,740 malignant (25.7%), 367,692 uncertain, 3,138,499 non-malignant.

### Problems met and how they were handled

| Problem | Handling |
|---|---|
| "Stromal" clusters that the classifier called tumour were being used as CNV reference | Run the classifier first; such clusters become candidates |
| Tumour-dominated units have almost no immune or stromal cells, so the whole unit becomes uncertain | Borrow reference cells from the same source (181 of 1,258 units needed this) |
| Low-CNV tumours: in uveal melanoma most classifier-positive cells failed the squared-deviation score | Add the correlation metric; 6,639 of 7,129 cells were then called malignant |
| Lymphoma: B cells are the tumour | B-cell clusters are candidates, never reference |
| Units with no candidate cells | No CNV run needed (62 units) |
| A classifier step hanging for more than 20 hours on a few units | Add a timeout and retry single-threaded |

### What to do with uncertain cells

Decide explicitly and record it. In the case study uncertain cells stayed in the microenvironment object with a flag, were excluded from the first module analysis, and later those in immune, stromal and endothelial lineages were readmitted with the flag kept. One global cluster collected uncertain epithelial-like cells from many sources (290,546 cells, 76.5% uncertain); its non-malignant members were sent back to per-cancer analysis and were not subclustered across cancers.

After the split, recompute HVGs on the non-malignant cells and rerun integration. Do not reuse the all-cell HVGs.
