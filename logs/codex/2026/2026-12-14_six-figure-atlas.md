# Six-figure atlas revision

Request and plan at base 89c77c347d0a87dfdbc32b474616b2e3910b7216. The earlier web article combined a legacy T-cell collection with reference clustering. Trace labels, reconstruct the matrix, recompute immune comparisons and vascular profiles, revise both articles, and separately refit the historical classifier. Start unknown. Evidence checked 2026-12-14 09:50 UTC / 17:50 UTC+8.

## Execution and provenance

Reviewed R4 comparison and discovery records, T4.17 masks, F9 scripts, MOFAcell and SGD transfer code, S2/S3 and the two previous articles. Commands included git show, Python analysis in a separate controlled run, Slurm submissions, XeLaTeX, pdftotext, pdftoppm, git diff and repository validation. Run 20261214_atlas_web_refit_v1 uses Python 3.11 in mofacell_dialogue. No original outputs replaced.

- Jobs 26710–26712 verified all 3,347,659 TME IDs and 1,196 reference units against the atlas. The unrefined name join omitted 49,430 plasma cells. The refined overlay recovered 1,974,309 unique cells with zero discrepancies in 52,624 entries. C1 is 323,346 after filtering. exact.py SHA256 bac69197749629ee804fe3c7949e60552eabe152c5b1edc35cd44f01ab24f5c7.
- Jobs 26708–26709 recomputed atlas weights, 579-unit CLR correlations, remodelling and MHC-II. The four CRC series overlap the atlas. The larger historical proxy contrast is not the direct atlas estimate. independent.py SHA256 04e2ada9136e0aeda28224e083499a4a4639556c4df66573769d93d59d5cac8d.
- Job 26713 estimated six exploratory expression correlations. Job 26707 used the original F9 spatial inputs, new 10 µm bins, 50 µm local fits and 1,000 unit bootstraps. curves.py SHA256 99899383f7dd7a92ff479110ca318bbe1a0c54f31ca8ca3c956b6c105228ef08. Local CRC rendering used the existing protected T4.17 cache. Only aggregate tables, rendered graphics, text and PDFs enter Git.
- Historical classifier refit launched 09:27 UTC / 17:27 UTC+8 with 8 CPUs per job. Jobs 26705 (full) and 26706 (source folds and projection) use check.py SHA256 0b8f7d1f96e187a87e2080d4147b5cd997bc87b41bc0dd14527bd13dacc557ad, seed 20261210 and max_iter 1500 with unchanged stopping tolerance. Both running at review. No claim of convergence, no predictions used in the main paper. Next verify each fit and the separate generalisation checks.

## Publication and boundaries

Replaced README.md and README.zh-CN.md with six main figures, eight extended figures, S4–S17, methods and links to the original supplementary record. Added assets/publication/six-figures. English and Chinese PDFs have 33 pages each. Web and full-resolution versions have identical extracted text within language. Figures, decimal values and link targets checked against the Git index. No genotype, direct oxygen measurement, physical ligand binding or completed mIF inferred. Suggested commit: Rebuild the bilingual paper around six atlas-derived figures.

Full repository validator still flags pre-existing oversize assets, unavailable working-tree links in the sparse checkout and a legacy path warning. The new tables passed. No unresolved local references in the three updated pages against the Git index.

At 09:52 UTC / 17:52 UTC+8 the initial non-fast-forward rejection was resolved by fetching and merging 6e9a38e7 without rewriting history. The maximum absolute difference across 144 correlation entries against that revision was 7.78e-16 or less. Sensitivity group assignments agree.

Publication verified at 09:52 UTC / 17:52 UTC+8 on remote main 1600a3805ba33675e25c828bb147c4b662e5a97b. All 19 files in the six-figure directory are tracked. The separate historical model remains under evaluation.
