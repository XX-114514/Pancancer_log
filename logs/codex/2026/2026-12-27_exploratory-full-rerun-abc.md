# 2026-12-27 Task Log: Exploratory Full Rerun of Tracks A, B, and C

- **Event timestamp**: `2026-12-27` (protocol frozen `00:50Z` / `08:50+08:00`; server computation completed `08:03Z` / `16:03+08:00`)
- **Evidence verification timestamp**: `2026-12-27T08:06Z` (`2026-12-27T16:06+08:00`)
- **Pre-execution protocol commit**: `57c483df` ([`docs/EXPLORATORY_FULL_RERUN_ABC_PROTOCOL_20261227.md`](../../../docs/EXPLORATORY_FULL_RERUN_ABC_PROTOCOL_20261227.md))
- **Epistemic label (G-11)**: **Post-hoc exploratory full rerun**. All prior strict preregistered runs remain untouched on server and in repository as the confirmatory baseline.

## 1. User Request

Advance the formal exploratory full rerun on the research server across three tracks (A & B parallel first, then C), incorporating Codex's audit against commit `a9d15d3c` while decoupling discovery, stability grading, biological specificity, and clinical association under a unified tiered-evidence framework:
- **Track A**: Full ICI patient-level clinical LMM ($Y_{ist}=\beta_0+\beta_1\text{Time}+\beta_2\text{Response}+\beta_3(\text{Time}\times\text{Response})+\gamma_s+u_i+\epsilon_{ist}$) + REML Meta + permutation across 92 CoVarNet modules, 35 DIALOGUE MCPs (highlighting 15 dual-replicated), and 36 Fixed Axes (removing the `>=5R/5NR` gate, including `GSE200996`), separating imaging vs pathological endpoints and decomposing `Δ_R` vs `Δ_NR`; PLUS full tumour CD8 TCR clonal dynamics across all eligible cohorts (including Shorer-overlapping sources & `GSE315928`/`GSE286827`, provenance-tiered).
- **Track B**: Unsupervised Xenium Prime 5K spatial cellular neighborhood (CN) discovery (`k=10` primary; `k=20, 30` and `ring>15µm` sensitivities), blinded to clinical labels, with within-section & macro-compartment stratified permutations, patient-level TNBC pCR/RD association, RCC core-vs-interface, and alignment to Atlas31 modules.
- **Track C**: All 13 Atlas31 L4 v1.4 `cluster_node` modules pan-cancer biology (OncoTree, Primary vs Metastasis with confound-vanishing check, Gavish 2023 malignant meta-program coupling), per-module LIANA+ consensus L–R with G-41/G-42/G-44/G-46 sensitivity, and bulk projection onto TCGA Pan-Cancer (9,164 patients) and 5 external bulk ICI cohorts.

## 2. Pre-Start State & Guardrails Checked

- Checked `origin/main` `GUARDRAILS.md` (up to `G-59`) and all five domain cards (`gene-space.md`, `annotation.md`, `modules.md`, `stats.md`, `server.md`), plus `GUARDRAILS_PRIVATE.md`, `AGENTS.md`, recent runs (`20261225_ici_atlas_v2_L4_niche_v1.md`, `20261227_ici_clonal_multisource_closeout_v1.md`, `20261226_ici_triad_spatial_proximity_v1.md`), and the server agent board.
- Verified no parallel session was executing overlapping tasks (G-02); posted G-54 claim notice on board topic `20261227_rerun-abc-exploratory` before computation.
- Verified server storage quota (`1559 / 2048 GB`) and created brand-new run directories under `${RUN_ROOT}` (G-03).

## 3. Initial Plan & Execution Summary

1. Freeze protocol in git (`57c483df`) before touching real data.
2. Run pre-execution synthetic calibration tests (`trackA_00_synth_test.py`, `trackB_00_synth_test.py`, `trackC_00_synth_test.py`) validating permutation FPR, LMM/REML recovery, G-52/G-53 TCR rules, kNN ARI & compartment-stratified null, G-44 ECM flagging, Cox permutation, and LIANA+ planted L–R recovery.
3. Execute Track A (`trackA_01_ici_clinical_lmm_meta.py`, `trackA_01b_r_lmertest_crosscheck.R`, `trackA_02_tcr_full_reanalysis.py`) and Track B (`trackB_01_xenium_cn_discovery.py`) in parallel, followed by Track C (`trackC_01_atlas31_biology_and_liana.py`, `trackC_01b_liana_per_module.py`, `trackC_02_tcga_and_ici_bulk.py`), all with `OMP/OPENBLAS/MKL_NUM_THREADS=1` (G-20).
4. Export only desensitized aggregate tables and sanitized scripts (`${PANCANCER_ROOT}`, `${DATA1_ROOT}`) into an isolated git worktree, verify G-30 compliance, merge `origin/main` cleanly, push to `main`, and report on the agent board.

## 4. Files Inspected & Commands Executed (Desensitized)

- **Read-only server inputs**:
  - Track A: `${RUN_ROOT}/20261225_ici_atlas_v2_L4_niche_v1/` patient-level matrices, `fixed_axis_scores`, `dialogue_scores`, `covarnet_scores`, specimen composition tables, and verified tumour CD8 TCR `clones` / `scores.gz` tables across 7 cohorts.
  - Track B (G-25 compliant read-only reuse): `${PANCANCER_ROOT}/atlas31_v14_spatial_20261223/{TNBC,MEL,RCC}_Xenium5K/annot/cells_layered_PRIVATE.pkl`.
  - Track C: `${RUN_ROOT}/20261222_atlas31_L4_v14/` (`units_private.tsv`, `confound/libraries.tsv`, `parenchyma.npz`, `pb_cluster.npz`, `covarnet_cluster_gate.tsv`), TCGA Pan-Cancer curated expression + Liu 2018 clinical endpoints, and 5 external bulk ICI cohorts (`IMvigor210`, `Riaz2017`, `Hugo2016`, `Jung2019_NSCLC`, `Rose2021_urothelial`).
- **Key commands**:
  - Synthetic calibration suites (`python3 track{A,B,C}_00_synth_test.py`) — all passed.
  - Production scripts (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 ...` and `Rscript trackA_01b_r_lmertest_crosscheck.R`) — all exited `0`:
    - Track A: `20m21s` (`TRACK_A_ALL_COMPLETE`)
    - Track B: `21m09s` (`TRACK_B_ALL_COMPLETE`)
    - Track C1: completed cleanly; Track C2 (`trackC_01b_liana_per_module.py`): `19m07s` (`TRACK_C2_COMPLETE`); Track C3 (`trackC_02_tcga_and_ici_bulk.py`): `6h39m52s` (`TRACK_C3_COMPLETE`).

## 5. Key Findings (Strictly Separating Observed Facts vs Interpretation)

- **Observed facts**:
  - **Track A** ([run record](../../../runs/20261227_rerun_trackA_ici_clinical_tcr_v1.md)): `s_diff_preex_minus_terminal` shifts positively (`R > NR` on treatment) in **both** `imaging_clinical` (`b3=+0.118`, R `lme4 +0.124`, `p_perm=0.0245`; comp-adj `p=0.0035`) and `pathological` (`b3=+0.111`, `p_perm=0.0270`; comp-adj `p=0.0195`). Negative `CD8_terminal_exhaustion`/`CD8_cytotoxic` interaction in `pathological` (`p=0.0120`/`0.0350`) is driven by **NR rising on treatment** (`Δ_NR=+0.086/+0.089`, `p<=0.0255`) while `Δ_R` stays flat (`p>0.42`); on raw scale `imaging_clinical` `CD8_cytotoxic` is non-significant (`p=0.266`). Non-ICI chemo comparator is null (`p>=0.65`). Across 7 TCR cohorts (`205,541` tumour CD8 cells), `Δ_exp_ge2` couples strongly to `Δ_Mye_CXCL9_IFN` (`r=+0.474`, `q=0.0105`, `n=71`) and `Δ_CD8_naive_mem` (`r=-0.374`, `q=0.0105`, `n=103`); `imaging_clinical` post-Tx expansion is consistently higher in R across provenance tiers (`Tier2_NonShorer q=0.028`, `I2=0%`), whereas `pathological` resections invert (`GSE286827` `novel_exp -0.160, p=0.021`), matching G-50 `epi_frac` loss (`p=0.0315`).
  - **Track B** ([run record](../../../runs/20261227_rerun_trackB_xenium_cn_v1.md)): Unsupervised `k=10` clustering on `6.53M` QC cells (`TNBC K=8`, `MEL K=12`, `RCC K=8`) independently recovered the `Mye_CXCL9 + CD4_CXCL13/CD8_Tex` triad niche in stroma/margin outside B-cell aggregates across all 3 cancers (`p_sec = p_strat = 0.0099`). In TNBC (`n=44`), `CN08` (`Mye_CXCL9 + CD4_CXCL13`) enriches in pCR across all 5 spatial scales including `ring>15µm` (`p_adj=0.0328–0.0410`, `q_bh_adj=0.156`), while perivascular `CN03` enriches in RD (`p_adj=0.0362`, `q=0.156`). Previously filtered Atlas31 modules `CM11`, `CM06`, `CM07`, and `CM08` map directly to conserved Xenium CNs (`cos = 0.664–0.920`).
  - **Track C** ([run record](../../../runs/20261227_rerun_trackC_atlas31_liana_bulk_v1.md)): `CM10` (metastasis-enriched, `q=0.016`) and `CM12` (primary-enriched, `q=0.0065`) survive full pri/met adjustment while `CM06` vanishes (`confound_warning_vanishes_after_adj=True`). 48 module × malignant-program couplings pass `q<0.05` (`CM03↔IFN +0.413`, `CM04↔Hypoxia/pEMT +0.271/+0.260`, `CM05↔Stress +0.384`, `CM08↔Hypoxia +0.222`). LIANA+ recovers canonical non-ECM axes (`CXCL8->ACKR1`, `C1QA->CD93`, `CXCL14->CXCR4`, `COL1A1->CD44`), while 0/650 pass G-42 pseudobulk covariation BH `<0.05` and 11/13 modules do not exceed random matched gene pairs (G-41). In TCGA (`n=7,127–9,051`), **`CM08`** (`OS HR=1.169`, `PFI 1.132`, `DSS 1.212`, all `q=0.013`; age+immune adj `HR=1.238–1.348`, `p<1e-21`) and **`CM04`** (`OS 1.105`, `PFI 1.072`, `DSS 1.130`, all `q=0.013`) are pan-cancer adverse prognostic niches. Across 5 external bulk ICI cohorts, **`CM03`** is the sole module passing BH `<0.05` on ICI survival (`HR=0.838`, `q=0.0237`, `I2=7.3%`), while **`CM06`** (`g=-0.307`, `p=0.0066`, `I2=0%`) and **`CM07`** (`g=-0.234`, `p=0.0377`, `I2=0%`) are the top baseline non-response/resistance signatures.
- **Interpretation**: Decoupling discovery from stability/coverage gates revealed three cross-modal, cross-cohort biological axes converging across scRNA, Xenium spatial, and bulk cohorts: (1) an inflamed `CXCL9–CXCL13–Tex / pDC–ISG` axis (`Track A` TCR coupling + `Track B CN08` pCR + `Track C CM03` ICI survival), (2) an immune-cold angiogenic/perivascular `Tip-EC–Pericyte` resistance axis (`Track B` TNBC `CN03` RD + spatial `CM06` cosine `0.66–0.82` + `Track C CM06/CM07` bulk ICI non-response), and (3) a hypoxic/pEMT `SPP1-Mac–CAF` & `SELE-EC–Myeloid` pan-cancer adverse survival axis (`Track C CM08/CM04` TCGA OS/PFI/DSS + spatial MEL `CN04` + Track A pathological `CM06` drop).

## 6. Failures & Corrections

1. **`trackC_00_synth_test.py` LIANA+ coverage check**: Initial 30-gene synthetic matrix triggered `liana` `assert_covered` (>98% resource missing). Fixed by seeding 120 consensus resource genes -> synthetic test passed.
2. **`trackC_01` `parenchyma.npz` row indexing (`1139 != 1128`)**: Caught by defensive assertion. Verified against existing `confound13.py` that `parenchyma.npz` is indexed by `units["lib"]` matching `confound/libraries.tsv` (1,139 rows), not `units_private.tsv` row order (1,128 rows). Patched to index strictly by `units["lib"].astype(int)` -> C1 completed cleanly.
3. **All-vs-all 128×128 LIANA+ RRA bottleneck**: Running `rank_aggregate` on all 128 clusters simultaneously built a ~30M-row table (21.7 GB RSS). Terminated cleanly by exact PID (G-24) and replaced with per-module `trackC_01b_liana_per_module.py` (13 × ~15 nodes, <0.4% RAM, 19m07s).

## 7. Files Added / Modified

- `runs/20261227_rerun_trackA_ici_clinical_tcr_v1.md` & `runs/snapshots/20261227_rerun_trackA_ici_clinical_tcr_v1/`
- `runs/20261227_rerun_trackB_xenium_cn_v1.md` & `runs/snapshots/20261227_rerun_trackB_xenium_cn_v1/`
- `runs/20261227_rerun_trackC_atlas31_liana_bulk_v1.md` & `runs/snapshots/20261227_rerun_trackC_atlas31_liana_bulk_v1/`
- `scripts/rerun_abc_20261227/` (10 sanitized analysis & synthetic-test scripts)
- `logs/codex/2026/2026-12-27_exploratory-full-rerun-abc.md` (this log) and `logs/daily/2026/2026-12-27.md` (daily summary bullet)

## 8. Validation, Unverified Items & Open Boundaries

- **Validated**: All synthetic tests passed; R `lme4/lmerTest` independently cross-checked Python LMMs; G-30 privacy/path/size check passed on all newly added files; `origin/main` fast-forward merged before commit/push.
- **Unverified / Epistemic boundaries**:
  - Entire rerun is **post-hoc exploratory** (G-11); clinical signals with `q_bh > 0.05` (e.g., TNBC `CN08`/`CN03` `q=0.156`, Track A `s_diff_preex_minus_terminal` `q=0.080–0.220`, bulk ICI response `CM06/CM03` `q=0.082`) require prospective external cohorts for confirmatory claims.
  - `pb_cluster.npz` covers `16,048` genes excluding `HLA-*` (G-34), so MHC-mediated L–R axes are not assessed in Track C2.
  - Neoadjuvant `pathological` resection cohorts exhibit G-50 tumour-eradication confounding (`epi_frac` lower in pCR) that likely explains inverted post-Tx TCR clonal direction.

## 9. Suggested Next Steps & Commit Message

- **Next steps**: Prioritize prospective/independent validation and mechanistic spatial-contact assays around the three converging exploratory axes (`CM03/CN08` inflamed triad, `CM06/CN03` perivascular angiogenic resistance, `CM08/CM04` hypoxic SPP1-Mac–CAF / SELE-EC adverse prognosis); keep strict preregistered runs alongside exploratory tiers in manuscript tables.
- **Commit message**: `Add exploratory full rerun results, run records, and sanitized scripts for Tracks A, B, and C (2026-12-27)`
