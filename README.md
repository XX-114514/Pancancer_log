<a name="top"></a>
<a name="progress"></a>

# Atlas31 | Myeloid, vascular and inflammatory signatures across human cancers

[简体中文](README.zh-CN.md) · [Research manuscript](MANUSCRIPT.md) · [Evidence audit 中文](VALIDATION.zh-CN.md) · [Annotation release](releases/atlas31_L4_v1.4/README.md)

## Research update · 27 December 2026

**Which tumour microenvironment signatures track prognosis, and which can we localise in tissue?** We compared 13 cluster-level modules from Atlas31 L4 v1.4 (2.38 million cells) with 6.53 million Xenium cells, TCGA and immunotherapy cohorts. Three themes emerged from this exploratory comparison. Individual tumours can exhibit several of them.

| Question | Evidence |
|---|---|
| Which scores track adverse outcomes? | Myeloid–stromal CM08 and endothelial–myeloid CM04 tracked malignant hypoxia and partial epithelial–mesenchymal transition. Across 8,518 TCGA patients, overall survival HRs per standard deviation were **1.169 and 1.105**. Both signatures reached permutation q = 0.013 separately for OS, PFI and DSS. |
| Which signatures resemble tissue neighbourhoods? | Vascular CM06 and CM07 resembled selected perivascular or endothelial neighbourhoods. Across four immune checkpoint inhibitor (ICI) cohorts, responders had lower CM06 scores (g = −0.307, model q = 0.082). None of the 13 response contrasts passed 5% FDR. |
| What changes during therapy? | In 71 patients from five sources, changes in the fraction of tumour CD8 cells in expanded clones correlated with changes in a CXCL9 myeloid programme (**ρ = 0.474, permutation q = 0.0105**). Separately, CM03 had a pooled HR of 0.835 in three ICI overall survival cohorts, with substantial influence from urothelial cohorts. |

![Thirteen modules across malignant programmes, TCGA and ICI outcomes](assets/publication/atlas31_abc/overview.png)

Asterisks denote permutation BH q < 0.05. Panel C shows descriptive model estimates with HR centred at one by subtraction. Colour ranges differ by panel.

**Limits of interpretation**　CM03, CM06 and CM07 were sensitive to technical coverage. CM04 and CM08 were sensitive to initialisation. All five failed at least one [original quality check](runs/20261223_atlas31_v14_cluster13.md). The [44-patient TNBC study](https://doi.org/10.1038/s41586-026-10469-9) concerns neoadjuvant chemotherapy. These results cannot establish ICI resistance or guide treatment selection.

[Clonal dynamics](runs/20261227_rerun_trackA_ici_clinical_tcr_v1.md) · [Spatial neighbourhoods](runs/20261227_rerun_trackB_xenium_cn_v1.md) · [Clinical projections](runs/20261227_rerun_trackC_atlas31_liana_bulk_v1.md) · [Cohort sensitivity](assets/publication/atlas31_abc/influence.png) · [Audit code](scripts/audit_atlas31_abc.py)

## Previous work

[Interferon study](IFN_20261227.md) · [Earlier findings](docs/homepage/PROGRESS_20261227.en.md) · [Data inventory](docs/homepage/DATA_AND_FIGURES_20261227.md) · [Study log](STATUS.md)

### Earlier manuscript

The [14 December two-scale paper](PREPRINT_20261214.md) retains the vascular-distance and malignant hypoxia study separately. Its 4,720,931 cells and the 4,757,021 immunotherapy cells refer to different resources and should not be summed.

<a name="abstract"></a>

[abstract](PREPRINT_20261214.md#abstract) · <a name="fig1"></a>[fig1](PREPRINT_20261214.md#fig1) · <a name="fig2"></a>[fig2](PREPRINT_20261214.md#fig2) · <a name="fig3"></a>[fig3](PREPRINT_20261214.md#fig3) · <a name="fig4"></a>[fig4](PREPRINT_20261214.md#fig4) · <a name="fig5"></a>[fig5](PREPRINT_20261214.md#fig5) · <a name="fig6"></a>[fig6](PREPRINT_20261214.md#fig6) · <a name="discussion"></a>[discussion](PREPRINT_20261214.md#discussion) · <a name="conclusion"></a>[conclusion](PREPRINT_20261214.md#conclusion) · <a name="methods"></a>[methods](PREPRINT_20261214.md#methods) · <a name="extended"></a>[extended](PREPRINT_20261214.md#extended) · <a name="references"></a>[references](PREPRINT_20261214.md#references) · <a name="supplement"></a>[supplement](PREPRINT_20261214.md#supplement) · <a name="data"></a>[data](PREPRINT_20261214.md#data)
