# Task Log: CM08 & CM04 TCGA Lineage Decomposition, Confounding & Joint/Synergy Audit

- **Date (UTC / UTC+8)**: 2026-12-30 08:13–10:20 UTC / 2026-12-30 16:13–18:20 UTC+8
- **Agent**: Antigravity (Gemini)
- **Guardrails Read**: `GUARDRAILS.md` (from `origin/main`), `guardrails/stats.md`, `guardrails/modules.md`, `guardrails/server.md`

## 1. User Request
Investigate whether the TCGA pan-cancer survival associations of Atlas31 L4 v1.4 bulk signatures **CM08** and **CM04** are driven by a single lineage, unadjusted stromal/endothelial/myeloid/purity confounding, or CM08–CM04 overlap, following a 3-step plan: (1) lineage-split subscores + joint Cox; (2) adjustment for general stromal/endothelial/myeloid abundance & tumor purity; (3) joint `CM08 + CM04` modeling and lineage interaction tests (`Lineage_A * Lineage_B`).

## 2. Starting Project State
- Checked `origin/main` (`150ee22f` → `20252f91`), `Project_v5/runs/`, and the shared server message board (`board.sh list`): no overlapping parallel session on CM08/CM04 TCGA lineage decomposition or purity/stroma confounding (G-02).
- Located exact Track C signature definitions (`c3_atlas31_13cm_bulk_signatures.tsv`), TCGA Toil RSEM TPM matrix, Liu 2018 survival/stage table, and independent PanImmune DNA covariates (ABSOLUTE purity & DNAm leukocyte fraction).

## 3. Initial Plan
1. Reproduce Track C TCGA OS/PFI/DSS baseline HRs in a fresh run directory (`${PANCANCER_ROOT}/Pan-cancer/python/PanCancer/Project_v5/runs/20261230_cm08_cm04_tcga_lineage_audit_v1/`, per G-03).
2. Run single-gene purity/lineage correlation and survival audit for all 60 CM08/CM04 genes.
3. Run Steps 1–3 with within-cancer permutation p-values (`B = 5,000`, G-10 primary) and validate against exact `PHReg` refit permutations (`B = 200`).

## 4. Files Checked & Commands Executed
- Read `origin/main:GUARDRAILS.md`, `guardrails/{stats,modules,server}.md`, `assets/publication/atlas31_article/README.md`, `MANUSCRIPT.md`, `c3_atlas31_13cm_bulk_signatures.tsv`, `c3_tcga_pancancer_survival_all13.tsv`, and server `trackC_02_tcga_and_ici_bulk.py` + `audit_tcga_purity.py`.
- Executed `${RUN_ROOT}/scripts/audit_cm08_cm04_tcga.py` (v1) and `${RUN_ROOT}/scripts/audit_cm08_cm04_tcga_v2_exact_perm.py` (v2) with `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1` (G-20).

## 5. Key Findings (Observed Facts)
- **Actual signature composition**: CM08 has 3 arms (`MonoMac` 9/10 covered, `TMIGD3` missing; `FibMural` 10/10; `DC` 10/10); CM04 has 6 arms (5 genes each: `EC`, `MonoMac`, `Gran`, `DC`, `FibMural`, `CD4T`).
- **Step 1**: CM08 is dual-lineage (`FibMural` OS HR 1.204, `MonoMac` 1.088 in 3-way joint, both `p_perm <= 0.0006`; `DC` turns protective `0.938`, `p_perm = 0.0044`). Grouping `DC + MonoMac` into `Myeloid` masks `MonoMac` (`1.016, p_perm = 0.485`). CM04 splits into 4 weak adverse arms and 2 protective arms (`DC`, `CD4T`), and its purest EC gene `APLNR` is null (`1.018`).
- **Step 2**: `CM04_FULL` collapses to null upon adjusting for `STROMA_PAN` alone (`OS 1.012, p_perm = 0.621`; `PFI 0.996`; `DSS 1.016`) and flips `< 1.0` after adding `HYPOXIA_CORE`. `CM08_FULL` survives full DNA purity + DNAm LF + general stroma + EC + pan-myeloid + pan-immune + age (`OS 1.170, p_perm = 0.0002`) and clinical stage (`1.136, p_perm = 0.0032`), but attenuates after adding `HYPOXIA_CORE + PROLIF_CORE` (`1.064, p_perm = 0.111`). Separating its two arms shows `CM08_FibMural` is explained by hypoxia/proliferation (`OS 1.013, p_perm = 0.735`), whereas `CM08_MonoMac` (`SPP1/TREM2/RAB42/MMP9/MMP12`) survives every control including hypoxia and proliferation (`OS 1.120, p_perm = 0.0024`; `PFI 1.081, 0.0192`; `DSS 1.139, 0.0072`).
- **Step 3**: In joint `CM08 + CM04` (`r = 0.681`), CM04 loses significance across all 3 endpoints and all adjustment tiers (`unadj OS 0.999, p_perm = 0.977`). For interactions, `CM08_MonoMac × CM08_FibMural` displays a consistent super-additive interaction across OS, PFI, and DSS under Rank-INT + quadratic controls (`A^2 + B^2`) even after full purity, general lineage, hypoxia, and proliferation adjustment (`OS HR_int = 1.079, p_perm = 0.0028`; `PFI 1.060, 0.0126`; `DSS 1.068, 0.0440`), mirrored by 2×2 median splits (`Both_Hi OS HR = 1.451` vs `MonoMac_Hi only 1.041` and `Fib_Hi only 1.148`). CM04 shows no positive synergy.

## 6. Failures & Corrections
- Initial ssh heredoc shell-quoting stripped single quotes around a dict key (`NameError`), fixed by compiling locally and streaming via stdin.
- v1 score permutation residualized covariates `Z` per-stratum instead of globally after stratum centering, breaking stratified Cox score orthogonality (`Z^T r_M = 0` holds globally, not per stratum). Fixed in v2 (`exact_global_z_residualize`), asserted `< 1e-5` orthogonality error on every model, and verified against `B = 200` exact `PHReg` refit permutations (`v2_04_score_vs_refit_validation.tsv`).

## 7. Files Modified / Added & Verification
- Added `runs/20261230_cm08_cm04_tcga_lineage_audit_v1.md`
- Added `runs/snapshots/20261230_cm08_cm04_tcga_lineage_audit_v1/*.tsv` (8 aggregate summary TSVs; zero patient rows)
- Added `logs/codex/2026/2026-12-30_cm08-cm04-tcga-lineage-audit.md`
- Verification: `git status`, `git diff --stat`, `bash scripts/validate_repository.sh`, and remote SHA verification after regular `git push`.

## 8. Unverified / Open Questions & Next Steps
- Unverified: External non-TCGA stage-matched bulk cohorts; matched random gene-null (`G-10` second arm) for the `CM08_MonoMac × CM08_FibMural` synergy term; cancer-type-specific heterogeneity of the `MonoMac × FibMural` synergy.
- Suggested next step: If revising the Atlas31 manuscript, drop claims of CM04 independent prognosis, prune the neutral/protective `CM08_DC` arm from any refined CM08 prognostic score, and test the `SPP1/TREM2 MonoMac × MatrixCAF FibMural` interaction in an independent external bulk cohort with matched gene-null controls.

## 9. Suggested Git Commit Message
`Record CM08 and CM04 TCGA lineage decomposition, confounding, and synergy audit`
