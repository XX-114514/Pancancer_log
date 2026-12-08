"""Per-shard column map and broad-lineage vocabulary for ICI atlas v2 (source-level config; no patient rows)."""
import re
import pandas as pd

# shard -> columns in the downloaded object; None = not available in the object
SHARDS = {
 "GSE123813_bcc": dict(library=["patient","treatment","sort"], patient="patient", major="cluster", fine="cluster", timepoint="treatment", tissue=None, response=None, capture="mixed_sorts_T_enriched", composition="state_valid"),
 "GSE123813_scc": dict(library=["patient","treatment"], patient="patient", major="cluster", fine="cluster", timepoint="treatment", tissue=None, response=None, capture="T_sorted", composition="state_valid", fixed_lineage="T"),
 "GSE200996": dict(library=["gsm"], patient="Patient_ID", major="CellType_ID", fine="CellType_ID", timepoint=None, tissue="tissue_from_file", response="Path_response", capture="CD45_enriched", composition="state_valid"),
 "GSE206325": dict(library=["cell_to_sample_ID"], patient=None, major=None, fine="cell_to_cluster", timepoint=None, tissue=None, response=None, capture="fraction_aware_check", composition="state_valid"),
 "GSE235863_cd45_9pt": dict(library=["sample"], patient="patient", major="major_cluster", fine="sub_cluster", timepoint=None, tissue="tissue", response=None, capture="CD45_enriched", composition="state_valid"),
 "GSE235863_cd8_5pt": dict(library=["sample"], patient="patient", major=None, fine="sub_cluster", timepoint=None, tissue="tissue", response=None, capture="CD8_sorted", composition="state_valid", fixed_lineage="T"),
 "GSE236581_metadata_v2": dict(library=["Ident"], patient="Patient", major="MajorCellType", fine="SubCellType", timepoint="Treatment", tissue="Tissue", response=None, capture="whole_tissue", composition="composition_valid"),
 "GSE241934_IIT": dict(library=["sampleID"], patient="sampleID", major="major_cell_type", fine="cell.type", timepoint=None, tissue=None, response="Pathological Response", capture="whole_tissue", composition="composition_valid"),
 "GSE241934_Real": dict(library=["sampleID"], patient="sampleID", major="major_cell_type", fine="cell.type", timepoint=None, tissue=None, response="Pathological Response", capture="whole_tissue", composition="composition_valid"),
 "GSE246613_immune": dict(library=["batch"], patient="cohort", major="celltype", fine="subcluster", timepoint="treatment", tissue=None, response="pCR", capture="CD45_pos_fraction", composition="composition_valid_with_nonimmune_fraction"),
 "GSE246613_nonimmune": dict(library=["batch"], patient="cohort", major="celltype_new", fine="subtype_new", timepoint="treatment", tissue=None, response="response_group", capture="CD45_neg_fraction", composition="composition_valid_with_immune_fraction"),
 "GSE266919_Bcell": dict(library=["Sample"], patient="Patient", major=None, fine="Subset", timepoint="Group", tissue="Tissue", response="Response", capture="lineage_split_object", composition="check_human_only", fixed_lineage="B"),
 "GSE266919_CD4Tcell": dict(library=["Sample"], patient="Patient", major=None, fine="Subset", timepoint="Group", tissue="Tissue", response="Response", capture="lineage_split_object", composition="check_human_only", fixed_lineage="T"),
 "GSE266919_CD8Tcell": dict(library=["Sample"], patient="Patient", major=None, fine="Subset", timepoint="Group", tissue="Tissue", response="Response", capture="lineage_split_object", composition="check_human_only", fixed_lineage="T"),
 "GSE266919_Myeloid": dict(library=["Sample"], patient="Patient", major=None, fine="Subset", timepoint="Group", tissue="Tissue", response="Response", capture="lineage_split_object", composition="check_human_only", fixed_lineage="Myeloid"),
 "GSE266919_NKcell": dict(library=["Sample"], patient="Patient", major=None, fine="Subset", timepoint="Group", tissue="Tissue", response="Response", capture="lineage_split_object", composition="check_human_only", fixed_lineage="NK"),
 "GSE294273": dict(library=["gsm"], patient=None, major=None, fine=None, timepoint=None, tissue=None, response=None, capture="whole_tissue", composition="composition_valid"),
 "GSE315928": dict(library=["sample_x"], patient="patient", major="annot_final", fine="annot_final", timepoint="timepoint", tissue=None, response="response", capture="T_cells_only_with_TCR", composition="state_valid", fixed_lineage="T"),
}
UNLABELLED = "Unlabelled"
BROAD = ["T","NK","B","Plasma","Myeloid","Mast","Epithelial_malignant","Fibroblast","Endothelial","Pericyte_SMC"]
_RULES = [
 ("Mast", r"mast"),
 ("Plasma", r"plasma"),
 ("NK", r"(^|[^a-z])nk|^ilc"),
 ("T", r"treg|cd4|cd8|tfh|th17|t[ _]?cell|^t$|gdt|^naive$"),
 ("B", r"^b([ _]|$|cell)"),
 ("Fibroblast", r"fibro|caf"),
 ("Pericyte_SMC", r"pvl|pericyte|smc"),
 ("Endothelial", r"^endo"),
 ("Epithelial_malignant", r"^epi|tumor|cancer|luminal|myoepithelial"),
 ("Myeloid", r"myeloid|^mye$|macro|mono|neutro|(^|[^a-z])[pcm]?dcs?([^a-z]|$)"),
]
def broad_from_label(x):
    s = str(x).strip().lower()
    for name, pat in _RULES:
        if re.search(pat, s):
            return name
    return UNLABELLED
LEGACY_MAJOR = {"T":"T","B":"B","Myeloid":"Myeloid","Neutrophil":"Myeloid","NK":"NK","Epithelial":"Epithelial_malignant","Plasma":"Plasma",
                "Fibroblast":"Fibroblast","Endothelial":"Endothelial","Mast":"Mast","Pericyte_SMC":"Pericyte_SMC"}
def broad_series(shard, obs):
    cfg = SHARDS[shard]
    fixed = cfg.get("fixed_lineage")
    col = cfg["major"] or cfg["fine"]
    if fixed:
        out = pd.Series(fixed, index=obs.index)
        if col is not None:
            lab = obs[col].astype(str).map(broad_from_label)
            # within a lineage-split object only Mast/Plasma re-assignments are accepted
            out = out.where(~lab.isin(["Mast","Plasma"]), lab)
        return out
    if col is None:
        return pd.Series(UNLABELLED, index=obs.index)
    u = pd.Series(obs[col].astype(str).unique())
    m = dict(zip(u, u.map(broad_from_label)))
    return obs[col].astype(str).map(m)
