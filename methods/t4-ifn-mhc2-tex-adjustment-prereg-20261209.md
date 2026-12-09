# T4 follow-up: malignant IFN/MHC-II state vs Tex/Tfh beyond T-cell abundance and IFN-gamma tone (pre-registration)

Written 2026-12-09 before any of the analyses below were run. The test follows the result of
`runs/20261209_integration_v2_tumor_covarnet_robustness_v1`. That result was a pair-level association between the malignant
Gavish MP17 "Interferon/MHC-II (I)" state and CD8 Tex LAG3 (r = 0.165) and CD4 Tfh-like CXCL13 (r = 0.179). It passed the
family-wise minP test.

## Question

Is the association explained by (a) how many T cells a tumour has, or (b) a general IFN-gamma tone of the tumour cells?
Or does it remain beyond both?

## Data

- Units: the 901 `tumor_units` of the first T4 version (>= 50 malignant cells).
  - Tex outcome: units with >= 20 R4 CD8T cells.
  - Tfh outcome: units with >= 20 R4 CD4T cells.
- Malignant expression: mean of `X` (integration_v2, log-normalised) over the malignant cells of a unit
  (`malignancy_v1` call = malignant).
- T-cell IFNG: mean `X` of IFNG over the R4 CD8T (and CD4T) cells of a unit.

## Variables

- **Outcomes:** CD8T_Tex_LAG3 share of CD8T (primary); CD4T_Tfh-like_CXCL13 share of CD4T (secondary).
  Both from the R4 author-zero frequency table. Analysed as arcsine-sqrt.
- **Exposures:**
  - E1: MP17 state fraction among malignant cells (first-version rule).
  - E2: unit mean MP17 programme score (continuous; mean `X` over the 50 MP17 genes).
  - E2a: MHC-II part of MP17 (HLA-D*, CD74).
  - E2b: the remaining interferon-stimulated part of MP17.
- **Covariates:**
  - T abundance: T/TME, CD8T/TME and lymphoid/TME (arcsine-sqrt), as in `niche_infiltration.py`.
  - Malignant IFN-gamma tone: mean `X` of IRF1, GBP4, GBP5, IFI16, SOCS1, IDO1, CXCL9, CXCL11, APOL1, APOL6, IL15RA, BATF2.
    None of these is an MP17 or MP18 gene.
  - Sensitivity covariates: CD8T IFNG; purity (malignant / all cells) and log malignant cell count.
- **Models (source means always removed):**
  - M0: none.
  - M1: + T abundance.
  - M2: + malignant IFN-gamma tone.
  - M3: M1 + M2 (primary).
  - M4: M3 + CD8T IFNG.
  - M5: M3 + purity.

## Inference

Only permutation p and matched-null p are interpreted.

- Partial Pearson r of the residualised exposure and the residualised outcome.
- p_perm: the residualised exposure is permuted within source, 10,000 times.
- p_gene (continuous exposures only): 2,000 random gene sets of the same size, matched on mean expression in malignant cells
  (20 bins). MP17, MP18 and the IFN-gamma set genes are excluded from sampling.
- Node specificity (M3, E1):
  - rank of Tex among all 44 TME nodes;
  - rank of MP17 among all 25 malignant states for the Tex outcome.

## Decision rule (fixed before running)

- "Survives adjustment" = under M3, Tex partial r > 0 with p_perm < 0.05 for E1, AND p_perm < 0.05 and p_gene < 0.05 for E2.
- Report the attenuation r(M3) / r(M0). Report Tfh the same way, as secondary.
- If E2a (MHC-II part) survives and E2b (ISG part) does not, the link is to tumour MHC-II rather than to interferon signalling in
  general; the reverse means the opposite. Both or neither: say so.

## Interpretation limits fixed in advance

- Malignant IFN-gamma tone is plausibly a mediator (T cells -> IFN-gamma -> tumour MHC-II), not only a confounder. Surviving M3
  means "beyond the measured IFN tone". Losing it under M3 does not show the association is spurious.
- Ambient RNA from immune cells could add IFN genes (e.g. CXCL9) to malignant profiles. Not corrected here.
- All results are cross-sectional associations between units.
