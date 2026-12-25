"""Unit & regression tests for Option A ICI Atlas v2 upstream remediation scripts."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPT_DIR / filename)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def test_p0_1_hvg_excludes_markers_and_sex():
    m03 = _load("m03", "03_scope_and_assemble_v3.py")
    genes = pd.Series(m03.MARKERS + m03.SEX_GENES + ["MT-ND1", "RPL10", "HSPA1A", "MKI67", "GENE_CLEAN_1", "GENE_CLEAN_2"])
    excl = m03.build_hvg_exclusion_mask(genes)
    kept = set(genes[~excl].tolist())
    assert kept == {"GENE_CLEAN_1", "GENE_CLEAN_2"}, f"Leakage into HVG candidates: {kept}"
    assert excl[genes.isin(m03.MARKERS)].all(), "Every MARKER must be excluded from HVG"
    assert excl[genes.isin(m03.SEX_GENES)].all(), "Every SEX gene (incl. XIST) must be excluded from HVG"


def test_p0_3_scrublet_recalibration_and_mad():
    m01 = _load("m01", "01_qc_mask_scrublet_v3.py")
    scores = np.array([0.10, 0.22, 0.30, 0.60, 0.19, np.nan])
    auto_thr = np.array([0.52, 0.52, 0.52, 0.52, 0.18, np.nan])
    orig_m = np.array(["scrublet_auto", "scrublet_auto", "scrublet_auto", "scrublet_auto", "scrublet_auto", "not_run_tiny_library"])
    thr_v3, call_v3, call_0p20, meth_v3 = m01.recalibrate_scrublet(scores, auto_thr, orig_m, cap=0.25)

    # Pathological 0.52 threshold must be capped to 0.25; genuine 0.18 valley must be preserved!
    assert np.allclose(thr_v3[:4], 0.25)
    assert np.isclose(thr_v3[4], 0.18)
    assert np.isnan(thr_v3[5])
    assert call_v3.tolist() == [False, False, True, True, True, False]
    assert call_0p20.tolist() == [False, True, True, True, False, False]
    assert meth_v3[0] == "scrublet_auto_capped_0p25"
    assert meth_v3[4] == "scrublet_auto_kept"
    assert meth_v3[5] == "not_run_tiny_library"

    # 5xMAD flags: detect extreme outlier without failing when MAD == 0
    umi = np.array([3000] * 10 + [300000, 10])
    ng = np.array([1500] * 10 + [1500, 50])
    mt = np.array([3.0, 3.1, 2.9, 3.0, 3.2, 2.8, 3.0, 3.1, 2.9, 3.0, 40.0, 3.0])
    fl = m01.mad_flags_for_group(umi, ng, mt)
    assert fl["mad_high_mt13"][10] == 1.0
    assert fl["mad_high_mt13"][0] == 0.0
    # Zero MAD yields NaN rather than silent False
    fl_zero = m01.mad_flags_for_group(np.full(5, 1000), np.full(5, 500), np.full(5, 2.0))
    assert np.all(np.isnan(fl_zero["mad_high_mt13"]))


def test_p1_2_reconciliation_and_quarantine():
    m03 = _load("m03", "03_scope_and_assemble_v3.py")
    C = pd.DataFrame(
        {
            "source": ["GSE206325", "GSE206325", "GSE305078", "GSE294273", "GSE315928", "GSE286827"],
            "shard": ["GSE206325", "GSE206325", "legacy_authority", "GSE294273", "GSE315928", "legacy_authority"],
            "library_key": [
                "GSE206325::S1",
                "GSE206325::UNMATCHED_S2",
                "GSE305078::GSM9161818_E001",
                "GSE294273::GSM8901614",
                "GSE315928::E12_B",
                "GSE286827::GSM8730271",
            ],
            "patient_key": ["", "", "GSE305078::", "", "GSE315928::E12", "GSE286827::P1"],
            "tissue": ["", "", "", "", "", ""],
            "response": ["", "", "", "", "", ""],
            "capture_scope": [
                "fraction_aware_check",
                "fraction_aware_check",
                "whole_tumor_patient_mapping_pending",
                "whole_tissue",
                "T_cells_only_with_TCR",
                "whole_tumor",
            ],
            "preliminary_screen_pass": ["True"] * 6,
            "n_genes": [1500] * 6,
            "total_counts": [4000] * 6,
            "pct_mt_13": [3.0] * 6,
            "doublet_call_v3": [False] * 6,
            "fail_ambient_high_contam": [False] * 6,
            "v1_residual_doublet": ["False"] * 6,
            "v1_annotation_exclude": ["False"] * 6,
            "v1_ex_vivo": ["False"] * 6,
        }
    )
    s206 = pd.DataFrame({"sample_ID": ["S1"], "tissue": ["tumor"], "patient_ID": ["P01"], "treatment_Resp": ["R"]}).set_index("sample_ID")
    recon = pd.DataFrame(
        {
            "candidate_library_key": [
                "GSE305078::GSM9161818_E001",
                "GSE294273::GSM8901614",
                "GSE315928::E12_B",
                "GSE286827::GSM8730271",
            ],
            "patient_workspace_key": [
                "GSE305078::specimen_proxy::GSM9161818",
                "GSE294273::HM002",
                "GSE315928::E12",
                "",
            ],
            "tissue_class_verified": ["tumour", "tumour_metastasis", "primary_tumour", "tumour"],
            "anatomical_site_verified": ["breast", "lymph_node: Inguinal LND", "stomach", ""],
            "capture_verified": ["", "", "T_cells_only_with_TCR", "Ficoll_enriched_tissue_infiltrating_lymphocytes"],
            "timepoint_verified": ["pre_any_treatment", "untreated", "pre", ""],
            "ici_administered_before_sample": ["no", "no", "no", ""],
            "treatment_or_group": ["", "", "", ""],
            "stage_verified": ["", "", "", ""],
            "response_original": ["", "", "", ""],
        }
    )
    C2 = m03.apply_reconciliation_and_quarantine(C, s206, recon)
    C3 = m03.assign_scope(C2)

    assert C3.loc[0, "patient_key"] == "GSE206325::P01" and C3.loc[0, "scope"] == "query_tumour"
    assert C3.loc[1, "patient_key"] == "GSE206325::unmatched::UNMATCHED_S2" and not C3.loc[1, "patient_verified"]
    assert C3.loc[1, "scope"] == "reference_nontumour"
    assert C3.loc[2, "patient_key"] == "GSE305078::specimen_proxy::GSM9161818" and C3.loc[2, "scope"] == "backbone"
    assert C3.loc[3, "tissue_class"] == "tumour_metastasis" and C3.loc[3, "scope"] == "query_tumour"
    assert C3.loc[4, "tissue_class"] == "tumour" and C3.loc[4, "scope"] == "query_tumour"
    assert C3.loc[5, "patient_key"] == "GSE286827::P1" and C3.loc[5, "composition_fraction_caveat"] == "Ficoll_enriched_TIL_per_20261210_recon"


def test_p0_2_ari_stability_decomposition():
    m06 = _load("m06", "06_cluster_and_stability_v3.py")
    raw1 = np.array([0, 0, 0, 1, 1, 1, 2, 2, 2])
    raw2 = np.array([1, 1, 1, 2, 2, 2, 0, 0, 0])  # identical clustering up to permutation -> ARI = 1.0
    post_on_sub1 = np.array([0, 0, 1, 1, 1, 1, 2, 2, 2])  # 1 cell smoothed by vote -> agree = 8/9
    post_all1 = np.array([0, 0, 1, 1, 1, 1, 2, 2, 2, 0, 1, 2])
    post_all2 = np.array([0, 0, 0, 1, 1, 1, 2, 2, 2, 0, 1, 2])
    st = m06.compute_stability_metrics(raw1, raw2, post_on_sub1, post_all1, post_all2)
    assert st["ari_raw_leiden_seed1_vs_seed2"] == 1.0
    assert abs(st["subsample_prevote_vs_postvote_agree"] - 8 / 9) < 1e-3
    assert st["ari_independent_subsample_postvote_all"] < 1.0


def test_p0_4_non_immune_consensus_no_false_pass():
    m07 = _load("m07", "07_consensus_broad_v3.py")
    rev = pd.DataFrame(
        {
            "marker_call": ["ambiguous", "Fibroblast", "Fibroblast", "Fibroblast", "Pericyte_SMC", "T"],
            "celltypist_low_majority": ["Endothelial", "Epithelial_malignant", "Fibroblast", "Fibroblast", "Fibroblast", "T"],
            "celltypist_low_majority_frac": [0.225, 0.80, 0.377, 0.85, 0.40, 0.96],
            "two_lineages_ge_0p4": [False, False, False, False, False, False],
        },
        index=[13, 99, 26, 7, 30, 10],
    )
    res = m07.evaluate_cluster_consensus(rev, min_ct_frac=0.50)
    # Regression checks for the exact v3 bugs found on server!
    assert not res.loc[13, "agree"] and res.loc[13, "review"]      # ambiguous vs Endothelial MUST NOT agree!
    assert not res.loc[99, "agree"] and res.loc[99, "review"]      # Fibroblast vs Epithelial MUST NOT agree!
    assert not res.loc[26, "agree"] and res.loc[26, "review"]      # Fibroblast w/ 0.377 CT frac MUST be reviewed!
    assert res.loc[7, "agree"] and not res.loc[7, "review"]        # Clean Fibroblast (0.85) passes
    assert not res.loc[30, "agree"] and res.loc[30, "review"]      # Pericyte_SMC MUST be reviewed!
    assert res.loc[10, "agree"] and not res.loc[10, "review"]      # Clean T (0.96) passes


if __name__ == "__main__":
    for fn in [
        test_p0_1_hvg_excludes_markers_and_sex,
        test_p0_3_scrublet_recalibration_and_mad,
        test_p1_2_reconciliation_and_quarantine,
        test_p0_2_ari_stability_decomposition,
        test_p0_4_non_immune_consensus_no_false_pass,
    ]:
        fn()
        print("PASS:", fn.__name__)
    print("ALL 5 UNIT/REGRESSION TESTS PASSED")
