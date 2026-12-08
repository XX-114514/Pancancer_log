# 1. Source admission and metadata

Goal: decide which studies may enter, and give every cell the same set of metadata fields, before any matrix work.

## Admission rules

Write the rules down before screening, apply them to every candidate, and keep a table with one row per candidate, a verdict and the reason. These are the rules used in the case study.

| Rule | Threshold used | Reason |
|---|---|---|
| No lineage enrichment | Exclude FACS/MACS lineage sorts (CD45+, CD45-, CD3+ and so on). Keep viability-only sorting | Composition and abundance are not comparable to whole-tumour libraries |
| Sequencing depth in range | Source median UMI within 1/3 to 3 times the cross-source median (median was 4,127) | Very shallow or very deep sources dominate HVGs and neighbours |
| Full gene space | At least 15,000 genes measured | Fewer means the authors already filtered genes |
| Enough patients | At least 3 patients | A source with 1 or 2 patients cannot be told apart from a patient effect |
| Tumour tissue only | Primary, metastasis, tumour thrombus. Drop adjacent normal, normal lymph node, blood, premalignant lesions, organoids, spatial samples | One biological context per atlas |
| One study once | Exclude a source that shares a PMID with one already included | Avoids duplicated cells under two accessions |
| Raw counts available | Integer counts with cell and sample metadata | Required for uniform processing |

Examples of exclusions these rules produced: a study that pooled CD45+ and CD45- sorts, a Microwell-seq study with median UMI at 0.16 times the cross-source median, a source that published only the authors' T-cell subset, a B versus non-B sorted pair.

Sources with an unusually high immune fraction but no reported enrichment were kept and labelled "no immune-specific enrichment reported". Record such judgement calls in the same table.

## One obs schema

Fix the schema first and fill it for every source. Keep the raw text next to each harmonised value so the mapping can be audited.

| Field | Content |
|---|---|
| `cell_id` | Globally unique: `source|original_cell_name`, or `source|sample|barcode` |
| `source`, `data_batch` | Accession; which ingest batch the source arrived in |
| `unit_id`, `sample_id` | The analysis unit (library or sample), prefixed with the source |
| `patient_id`, `patient_id_rule` | Source-prefixed patient key, and how it was derived (`recorded`, `source_rule`, `assumed_one_unit_per_patient`, `GEO_sample_record`) |
| `analysis_main`, `analysis_fine`, `oncotree_code` | Harmonised cancer type (OncoTree) at two resolutions |
| `sampling_site`, `material_detail` | `primary_organ_site`, `metastatic_site`, `tumour_thrombus`, `unspecified`; raw description |
| `treatment_status`, `treatment_detail`, `treatment_rule` | `untreated_or_pretreatment`, `on_or_after_treatment`, `other`, `unknown`; raw text; evidence source |
| `fresh_frozen`, `fresh_frozen_detail` | `fresh`, `cryopreserved_or_frozen`, `fresh_or_cryopreserved`, `unknown` |
| `technology` | Platform and chemistry |
| `qc_flag` | Which QC path the cell came through (inherited from the authors, or the atlas's own QC) |
| `origin_store`, `origin_native_row` | Pointer back to the row in the original object |

## Things that go wrong

- **Patient keys are unique only within a source.** The same patient can appear in two studies and cannot be detected from the count matrix. Say so wherever patient counts are reported.
- **Sample names are not always patient names.** In one liver cancer source, patient numbers repeated across two sets with different cancer types, so each sample had to be treated as its own patient (the paper reported 19 patients for 19 samples). Check sample and patient counts against the paper.
- **"Unknown" is common.** In the case study, treatment status was unknown for 1.90M of 4.72M cells and fresh/frozen for 2.08M. Keep `unknown` as a category. Do not infer it.
- **Sources mix QC histories.** Some cells arrive already filtered by the authors and some from raw matrices. Keep `qc_flag` so sensitivity analyses can stratify by it.
- **Per-source parsing rules multiply.** Each source needs its own block of rules for sample to patient, site and treatment. Keep them in one reviewed table or config per source, not scattered through versioned scripts.

## Duplicate detection across sources

After ingest, fingerprint every cell from raw counts and compare across sources.

- A full-profile fingerprint identical across two sources means a duplicated cell. The case study found 0.
- A fingerprint of the top 50 genes matched for 519 cells across 76 source pairs, scattered across unrelated cancer types. These were low-complexity coincidences, not duplicates.

Run the full-profile check as a gate and the top-gene check as a diagnostic.

## Coverage reporting

Report cells, units, patients and sources per cancer type, sampling site, treatment status, technology and QC flag. State which cancer types have a single source: every cross-cancer claim about them is confounded with that source.
