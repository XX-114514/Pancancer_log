"""Audit existing ICI test subset and TNBC spatial panel. Aggregates only."""
from pathlib import Path
import sys
import h5py
import pandas as pd
import zarr
from anndata.io import read_elem

project, registry, wave = map(Path, sys.argv[1:])
spatial = project/"data_expansion_20260909/processed/GSE348499/GSE348499_TNBC_Xenium5K.raw_spatial.h5ad"
with h5py.File(spatial) as f:
    genes = set(f["var"][f["var"].attrs.get("_index","_index")][:].astype(str))
    panel = "FOLH1 PGF ESM1 PECAM1 VWF CDH5 HIGD1B RGS5 PDGFRB ACTA2 MYH11 CA9 SLC2A1 BNIP3".split()
    print("panel", len(genes), {g:g in genes for g in panel}, flush=True)
    print("boundary fields", [x for x in f["obs"] if "bound" in x or "polygon" in x])
r = pd.read_table(registry/"manifests/combined_source_registry.tsv")
m = pd.read_table(wave/"tests_expanded_v2/unit_program_scores_private.tsv.gz")
m = m.loc[m.source.eq("GSE266919") & m.phase.eq("pre") & m.resp_img.isin(["R","NR"]),
          ["patient_key","resp_img"]].drop_duplicates()
assert len(m) == m.patient_key.nunique() == 23
frames = []
for item in r.loc[r.cohort.eq("GSE266919") & r.version.eq("v2_new")].itertuples():
    obs = read_elem(zarr.open_group(item.count_pointer, mode="r")["obs"])
    x = obs.loc[obs.Group.eq("Pre-treatment"), ["Patient","Treatment","Efficacy","Response"]].astype(str)
    frames.append(x.drop_duplicates())
x = pd.concat(frames).drop_duplicates()
x["patient_key"] = "GSE266919::" + x.Patient
z = m.merge(x, validate="1:1")
assert len(z) == 23 and (z.resp_img == z.Response).all()
print(pd.crosstab(z.Treatment,z.Response))
print(pd.crosstab(z.Efficacy,z.Response))

def evaluate():
    from fold_scores import prepare, run
    orig = next((project/"runs").glob("20261209_ici_atlas_v2_full_integration*/v5_tex/expr/unit_compartment_expression_private.npz"))
    new = wave/"new_units/new_unit_compartment_expression_private.npz"
    meta = pd.read_table(wave/"tests_expanded_v2/unit_program_scores_private.tsv.gz", index_col=0)
    patients, arrays, genes = prepare(orig, new, meta)
    keep = ~patients.patient_key.isin(z.loc[~z.Treatment.str.contains("Anti-PD-L1"), "patient_key"])
    assert keep.sum() == 78
    results, intervals = run(patients[keep], {k:v[keep.values] for k,v in arrays.items()}, genes)
    results.to_csv(Path(__file__).with_name("sensitivity.tsv"), na_rep="NA", sep="\t", index=False)
    intervals.to_csv(Path(__file__).with_name("intervals.tsv"), sep="\t", index=False)

    subset = keep & patients.source.isin(["GSE246613","GSE266919"])
    assert subset.sum() == 39
    results, intervals = run(patients[subset], {k:v[subset.values] for k,v in arrays.items()}, genes)
    results.to_csv(Path(__file__).with_name("tnbc.tsv"), na_rep="NA", sep="\t", index=False)
    intervals.to_csv(Path(__file__).with_name("tnbc_intervals.tsv"), sep="\t", index=False)


if __name__ == "__main__":
    evaluate()
