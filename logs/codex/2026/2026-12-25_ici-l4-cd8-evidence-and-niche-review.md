# ICI L4 v1 CD8 evidence and next niche analysis review

- Evidence retrieved: 2026-12-25 UTC / UTC+8; historical event dates follow the cited records.
- Request: verify whether the CD8 findings belong to the latest ICI atlas and propose further multicellular niche analyses using that release.
- Starting state: original checkout clean, one commit behind fetched origin/main. Read the latest remote snapshot in an isolated worktree at `a98eec146f05597fd32650876ec74b4ef29f6d10`; preserved the original checkout.
- Rules read: AGENTS, remote GUARDRAILS; annotation, gene-space, modules and stats cards; README, current STATUS/ROADMAP/TODO sections, RUNTIME_SYNC, Cloud development guidance, Atlas31 release/ADR and ICI release records.

## Observed evidence

1. [ICI release record](../../../runs/20261223_ici_atlas_v2_p0_p2_recheck_L4_v1.md) and [handoff](2026-12-25_ici-atlas-v2-p0-p2-recheck-and-L4v1-release.md): ICI Atlas v2 L4 v1 has 4,757,021 cells, 234 clusters, 136 eligible clusters, 4,299,652 eligible cells, and 37/24/136 identity/state/cluster nodes. It is distinct from Atlas31 L4 v1.4.
2. Ran the ICI public release verifier successfully. This verifies public release structure/checksums, not patient-level biological effects or private input correctness.
3. [Historical wave-one results](../../../inventories/analysis/2026-12-14/ici_atlas_v2_cohort_expansion_wave1_v1/tests_expanded/README.md): terminal exhaustion paired change moved from +0.212 to -0.038 (permutation p=0.753, gene-null p=0.959); no robust treatment-wide increase. Historical Tex–Tph covariance r=0.579, permutation p=0.0001, gene-null p=0.007; Tex–Treg gene-null p=0.195. These results predate latest identity/clinical repairs.
4. Historical response association also predates the correction of GSE246613 to pathological. Its published imaging-family robustness therefore cannot be inherited by the new release. Code `61_cohort_expansion_tests.py` constructs response contrasts from all response-eligible units, averages by patient and does not restrict X3 to pre; historical response association is not evidence for a baseline-only claim. Historical scores standardise gene expression across units; latest 74b scores average measured log1p-CP10K genes. Numerical scales differ.
5. [CoVarNet results](../../../docs/ICI_ATLAS_V2_COVARNET_PILOT_PREREG_20261210.md): source balancing made previously passing K4 CM02/K8 CM04 treatment rules fail in all 50 draws; K selection also changed. [DIALOGUE results](../../../docs/ICI_ATLAS_V2_DIALOGUE_PILOT_PLAN_20261211.md): all five programs failed the prespecified leave-source stability criterion. These are historical pilot findings, not latest-release reruns.
6. Latest release summaries report 114 paired-ready patients and 211/192/161 true-ICI four/five/six-view units. User's draft reports stricter 111 pairs, 133 baseline-response patients and 49/30 paired four/six-view patients. The denominators differ by scope; private tables and draft check.py were not available locally to independently reconcile them.
7. `76_p2_atlas31_style_release.py` uses nonQ stromal/endothelial counts for niche eligibility but main counts for other lineages. Existing eligibility is not proof that every downstream main-only feature is measurable.

## Recommendations, not new findings

- Keep CD8 paired-change replication separate from de novo niche discovery. Recheck the Tex–CXCL13 CD4 axis on current CD8_ab/CD4 identities, with matched gene nulls and source-aware patient inference.
- Start with CD8/CD4/myeloid state coupling; prioritise CXCL9/IFN myeloid as a historical exploratory partner, and antigen-presentation/DC states as separate hypotheses. Add stromal/vascular and B/plasma arms only after their sample-level coverage audit.
- Derive unsupervised programs without response labels, balance sources and patient contribution, and fit preprocessing as well as programs inside each source-held-out fold. Do not inherit historical CM numbering or DIALOGUE internal p values as biological evidence.
- Keep abundance, cell-intrinsic state and spatial organisation distinct. Test baseline association, treatment-associated change and R/NR difference in change as separate families with separate endpoint definitions. Paired state covariance needs within-patient treatment differences and lineage-pair matching nulls, not only pooled sample correlation.
- Prioritise whether partner states add information beyond CD8 alone; label this exploratory conditional association unless genuinely independent validation is feasible. Do not fit an underpowered predictive classifier or infer ICI-specific benefit without a suitable treatment comparator.
- Use spatial validation after candidate selection, with panel-qualified markers, patient-level replication, local-density/region controls and expression-matched marker nulls. No communication mechanism follows from pseudobulk ligand/receptor coexpression.

## Execution and boundaries

- Commands: git fetch/status/show/grep/ls-tree/log, targeted rg/sed reads, isolated worktree creation, public `verify.py`, repository validation and diff checks.
- No new expression, response, spatial or treatment-effect calculations; no private patient/cell rows copied; no server scientific jobs started or modified.
- One initial external-paper-query attempt failed because the default interpreter lacked requests; after locating the exact project repository, the review used project evidence instead. Initial reads of newly added scripts in the stale checkout failed; corrected by reading the fetched commit in an isolated worktree.
- Changed only this review log. Scientific source records and current project status were not rewritten.
- Suggested commit: `docs: verify ICI L4 CD8 evidence and outline niche priorities`.
- Validation: release verifier passed; review-log relative links passed; diff whitespace check passed. Full repository validator reported 12 errors and 1 warning in existing files (including historical TSV widths, data-format/file-size checks and broken links); none involved this new log. Those unrelated historical files were preserved. Publication follows the repository's standing normal-push instructions.
