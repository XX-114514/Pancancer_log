# ICI Atlas v2 L4 v1 — CoVarNet / DIALOGUE & Niche-Response Scripts

Sanitized execution scripts corresponding to [runs/20261225_ici_atlas_v2_L4_niche_v1.md](../../runs/20261225_ici_atlas_v2_L4_niche_v1.md) and pre-registration [docs/ICI_ATLAS_V2_L4_NICHE_EXECUTION_PREREG_20261225.md](../../docs/ICI_ATLAS_V2_L4_NICHE_EXECUTION_PREREG_20261225.md).

## Environment Variables
All server-specific absolute paths have been sanitized. Before running in a compute environment, set:
- `PANCANCER_BASE`: base directory containing the `Pan-cancer/` tree and conda environments.
- `PANCANCER_UPSTREAM`: directory containing the upstream ICI Atlas v2 remediation release (`20261217_ici_atlas_v2_upstream_remediation_v1`).

## Script Execution Order
1. `p0_03_split_power_bench.py`: Blind source-stratified 3-fold patient split, MDE simulation, resource benchmark, and frozen `feature_contract.json`.
2. `build_shared_cache.py`: Build verified `unit_compartment_expr_private.h5` (full-library CP10K + `log1p` + `G-33` unit masks) and 8 CoVarNet frequency matrices (`max_abs_err = 7.34e-6` read-back check).
3. `p1_legacy_candidates.py`: Pre-registered legacy H1–H5 / C0 structural, dynamic delta, paired change, and endpoint-stratified clinical evaluation (10,000 permutations + 1,000 matched gene nulls).
4. `p2a_covarnet_worker.R` + `p2a_covarnet_orchestrator.py`: Official frozen `QiangShiPKU/CoVarNet` (`e59b3149`) across 14 designs (rank surveys K=2..20, 50 balanced draws, 3 seeds, full LOSO, sensitivities, 3-fold OOF).
5. `p2b_dialogue_worker.R` + `p2b_dialogue_orchestrator.py` + `p2b_reexport_from_rds.R` + `p2b_dialogue_analyze_and_project.py`: Official frozen `DIALOGUE 1.0` (`9c146ccf`) across 75 fits, underscore-fix exact multi-view re-export (`4,632/4,632` verified), stability/LOSO/sensitivity/OOF analysis, and frozen held-out projection.
6. `p3_eval_and_integration.py`: Held-out CoVarNet maxT + DIALOGUE confounds, Deliverable 3 (`module_evidence.tsv`), `CM × DIALOGUE` convergence matrix, and Deliverable 4 (`candidate_bridge.tsv`).
7. `p4_clinical_and_figures.py` + `p4_make_figures.py`: Endpoint-stratified held-out clinical tests, Plan §9.5 beyond-CD8 conditional check, Deliverable 5 (`clinical_evidence.tsv`), and all 4 figure groups (`fig1`–`fig4`).
8. `p4b_audit_reconciliation.py`: Read-only peer-audit reconciliation (raw-scale CD8 paired primary on `111`/`109` pairs, CoVarNet full-union zero-padded cosine verification, DIALOGUE joint-BH & small-side audit, and post-P1 exploratory same-specimen/ISG-adjusted 3-lineage delta triad).

> Note: In the archived `p2b_dialogue_worker.R` and `p2b_dialogue_orchestrator.py`, intermediate cleanup calls (`unlink`/`shutil.rmtree`) are commented out per the 2026-12-25 execution review (`docs/reviews/ICI_L4_GEMINI_EXECUTION_REVIEW_20261225.md`). For any future v1.1 refit, also replace `hash(s_out)` in LOSO sampling with a fixed source→seed dictionary as recorded in `docs/ICI_L4_NEXT_RUN_20261225.md`.
