"""Cohort expansion, batch one: per-unit, per-compartment mean log expression for GSE314906 and GSE232240, built the
way 53_tex_unit_expression.py built it for the original 393 units so that the two can be concatenated.

Spec: docs/ICI_ATLAS_V2_COHORT_EXPANSION_PRESPEC_20261213.md, sections 3, 4 and 8, amendments 1 and 5-8.
  per cell  -> counts over the panel genes the source has, CP10K over those genes, then log1p (as in 53)
  per unit  -> arithmetic mean over the unit's cells of the compartment; detection rate likewise (as in 53)
  compartments come from the depositor's labels (clause 3.2 and amendment 6), never from our own marker call
  panel genes a source lacks are NaN for that source's units; nothing is imputed
The unit floor is the discrete preregistration's, unchanged: T/NK >= 200 and CD4 >= 100 and CD8 >= 100.
No score, no program and no test is computed here.
usage: 60_new_source_unit_expression.py PANEL H5AD_GSE314906 COUNTS_GSE232240 META_GSE232240 OUT_DIR"""
import os, sys, json, gzip, time
from pathlib import Path
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "4"
import numpy as np, pandas as pd, scipy.sparse as sp, h5py

panel_f, h5_f, cnt_f, meta_f, out = sys.argv[1:6]
out = Path(out); out.mkdir(parents=True, exist_ok=True); t0 = time.time()
say = lambda *m: print(*m, round(time.time() - t0), "s", flush=True)
COMPS = ("CD4", "CD8")
PANEL = pd.read_csv(panel_f, sep="\t").gene_symbol.astype(str).to_numpy(); nG = len(PANEL)
pcol = {g: i for i, g in enumerate(PANEL)}
FLOOR = dict(TNK=200, CD4=100, CD8=100); MIN_UNITS_PER_SOURCE = 5

def accumulate(X, comp, ucode, nU, SUM, DET, NC):
    """X: cells x panel CSR of log1p(CP10K). Adds into the per-unit sums exactly as 53 does."""
    for c in COMPS:
        m = np.flatnonzero(comp == c)
        if not len(m): continue
        I = sp.csr_matrix((np.ones(len(m)), (ucode[m], np.arange(len(m)))), shape=(nU, len(m)))
        Xi = X[m]
        SUM[c] += (I @ Xi).toarray()
        B = Xi.copy(); B.data = np.ones_like(B.data)
        DET[c] += (I @ B).toarray()
        NC[c] += np.bincount(ucode[m], minlength=nU)

def normalise(M):
    """CP10K over the columns present, then log1p: the transform of 53, applied to a cells x panel count matrix."""
    M = M.tocsr(); M.sum_duplicates()
    tot = np.asarray(M.sum(1)).ravel()
    X = (sp.diags(np.where(tot > 0, 1e4 / np.maximum(tot, 1), 0.0)) @ M).tocsr()
    X.data = np.log1p(X.data)
    return X, tot

# ================================================================ GSE314906 (h5ad, raw/X integer counts)
h = h5py.File(h5_f, "r")
def cat(n):
    g = h["obs/" + n]
    if isinstance(g, h5py.Group):
        c = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g["categories"][:]]); k = g["codes"][:]
        return np.where(k >= 0, c[np.maximum(k, 0)], "NA")
    v = g[:]; return np.array([x.decode() if isinstance(x, bytes) else x for x in v], dtype=object)
O = pd.DataFrame({c: cat(c) for c in ("patient", "sample", "sample_type", "cell_type_correct", "subtype",
                                      "mandard_score", "prognosis", "tumor_cell_remain", "treatment_group", "treatment")})
say("GSE314906 cells", len(O))
isT = O.cell_type_correct.eq("T").to_numpy()
st = O.subtype.astype(str)
comp = np.where(isT & st.str.startswith("CD8_").to_numpy(), "CD8",
        np.where(isT & (st.str.startswith("CD4_") | st.str.startswith("Treg")).to_numpy(), "CD4", ""))
phase = O.sample_type.map({"Baseline": "pre", "Treat": "post"})
assert phase.notna().all(), "unexpected sample_type"
O["unit"] = "GSE314906|GSE314906::" + O.patient.astype(str) + "|" + phase + "|tumour"
chk = O.groupby(["patient", "sample_type"])["sample"].nunique()
assert chk.max() == 1, "more than one sample per patient x timepoint"

def per_patient_const(col):
    g = O.groupby("patient")[col].nunique(dropna=False)
    assert g.max() == 1, f"{col} varies within a patient"
    return O.groupby("patient")[col].first()
mand, prog, rem = per_patient_const("mandard_score"), per_patient_const("prognosis"), per_patient_const("tumor_cell_remain")
tg = per_patient_const("treatment_group")

units314 = pd.Index(sorted(O.unit.unique())); code = {u: i for i, u in enumerate(units314)}; nU = len(units314)
uc_all = O.unit.map(code).to_numpy()
cnt = pd.DataFrame({"unit": O.unit, "TNK": isT, "CD4": comp == "CD4", "CD8": comp == "CD8"}).groupby("unit").sum()

rv = np.array([x.decode() for x in h["raw/var/_index"][:]])
dup = pd.Series(rv).duplicated(keep=False)
colmap = np.array([pcol.get(g, -1) for g in rv])
present314 = np.zeros(nG, bool); present314[colmap[colmap >= 0]] = True
say("GSE314906 raw genes", len(rv), "duplicated symbols", int(dup.sum()), "panel genes present", int(present314.sum()))

SUM = {c: np.zeros((nU, nG)) for c in COMPS}; DET = {c: np.zeros((nU, nG)) for c in COMPS}; NC = {c: np.zeros(nU, np.int64) for c in COMPS}
iptr = h["raw/X/indptr"][:]; IDX, DAT = h["raw/X/indices"], h["raw/X/data"]
keep_rows = np.flatnonzero(comp != ""); BS = 20000; panel_frac = []
for s in range(0, len(O), BS):
    e = min(s + BS, len(O)); rows = keep_rows[(keep_rows >= s) & (keep_rows < e)]
    if not len(rows): continue
    a, b = int(iptr[s]), int(iptr[e])
    ind = IDX[a:b]; dat = DAT[a:b].astype(np.float64); ip = iptr[s:e + 1] - a
    full = sp.csr_matrix((dat, ind, ip), shape=(e - s, len(rv)))[rows - s]
    alltot = np.asarray(full.sum(1)).ravel()
    full = full.tocoo(); pc = colmap[full.col]; k = pc >= 0
    M = sp.csr_matrix((full.data[k], (full.row[k], pc[k])), shape=(len(rows), nG))
    X, tot = normalise(M)
    panel_frac.append(tot / np.maximum(alltot, 1))
    accumulate(X, comp[rows], uc_all[rows], nU, SUM, DET, NC)
    if (s // BS) % 5 == 0: say("  GSE314906 block", s)
h.close()
pf314 = np.concatenate(panel_frac)
R314 = dict(SUM=SUM, DET=DET, NC=NC, units=units314, present=present314, panel_frac_median=float(np.median(pf314)))

T314 = pd.DataFrame(index=units314)
T314["source"] = "GSE314906"
T314["patient"] = [u.split("|")[1].split("::")[1] for u in units314]
T314["patient_key"] = "GSE314906::" + T314.patient
T314["phase"] = [u.split("|")[2] for u in units314]
T314["timepoint"] = T314.phase.map({"pre": "Baseline", "post": "Treat"})
T314["tissue_class"] = "tumour"; T314["cancer_type"] = "ESCC"
for c in ("TNK", "CD4", "CD8"): T314["n_" + c] = cnt[c].reindex(units314).astype(int).to_numpy()
ms = pd.to_numeric(T314.patient.map(mand), errors="coerce")
T314["resp_path"] = np.where(ms.isna(), None, np.where(ms <= 2, "R", "NR"))
rm = pd.to_numeric(T314.patient.map(rem), errors="coerce")
T314["resp_path_sens"] = np.where(rm.isna(), None, np.where(rm <= 0.1, "R", "NR"))
pg = T314.patient.map(prog).astype(str)
T314["resp_img"] = np.where(pg.isin(["CR", "PR"]), "R", np.where(pg.isin(["SD", "PD"]), "NR", None))
T314["mandard_score"] = ms.to_numpy(); T314["tumor_cell_remain"] = rm.to_numpy(); T314["prognosis"] = pg.to_numpy()
T314["treatment_group"] = T314.patient.map(tg).astype(str)
T314["seq_run"] = ""; T314["cross_run_pair"] = False; T314["batch_matched"] = True
say("GSE314906 units", nU)

# ================================================================ GSE232240 (dense genes x cells text, integer counts)
meta = pd.read_csv(meta_f, sep="\t", dtype=str)
with gzip.open(cnt_f, "rt") as f:
    cells = f.readline().rstrip("\n").split("\t")
    assert list(meta.cell_id) == cells or set(meta.cell_id) == set(cells), "matrix and metadata cells differ"
    meta = meta.set_index("cell_id").loc[cells].reset_index()
    rr, cc, vv = [], [], []; present232 = np.zeros(nG, bool); seen = set(); alltot232 = np.zeros(len(cells))
    for line in f:
        t = line.index("\t"); g = line[:t]
        v = np.array(line[t + 1:].rstrip("\n").split("\t"), dtype=np.float64)
        assert len(v) == len(cells), g
        alltot232 += v
        if g not in pcol: continue
        assert g not in seen, "duplicated gene " + g; seen.add(g)
        j = pcol[g]; present232[j] = True; nz = np.flatnonzero(v)
        rr.append(nz); cc.append(np.full(len(nz), j)); vv.append(v[nz])
M232 = sp.csr_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))), shape=(len(cells), nG))
assert np.allclose(M232.data, np.round(M232.data)), "GSE232240 counts are not integers"
say("GSE232240 cells", len(cells), "panel genes present", int(present232.sum()))
ct = meta.cell_type.to_numpy()
comp2 = np.where(ct == "CD8", "CD8", np.where(ct == "CD4", "CD4", ""))
meta["unit"] = "GSE232240|GSE232240::" + meta.patient + "|" + meta.timepoint + "|tumour"
units232 = pd.Index(sorted(meta.unit.unique())); code2 = {u: i for i, u in enumerate(units232)}; nU2 = len(units232)
uc2 = meta.unit.map(code2).to_numpy()
X2, tot2 = normalise(M232)
SUM2 = {c: np.zeros((nU2, nG)) for c in COMPS}; DET2 = {c: np.zeros((nU2, nG)) for c in COMPS}; NC2 = {c: np.zeros(nU2, np.int64) for c in COMPS}
keep2 = np.flatnonzero(comp2 != "")
accumulate(X2[keep2], comp2[keep2], uc2[keep2], nU2, SUM2, DET2, NC2)
pf232 = (tot2 / np.maximum(alltot232, 1))[keep2]
R232 = dict(SUM=SUM2, DET=DET2, NC=NC2, units=units232, present=present232, panel_frac_median=float(np.median(pf232)))

cnt2 = pd.DataFrame({"unit": meta.unit, "TNK": np.isin(ct, ["CD8", "CD4", "NK"]), "CD4": ct == "CD4", "CD8": ct == "CD8"}).groupby("unit").sum()
T232 = pd.DataFrame(index=units232)
T232["source"] = "GSE232240"
T232["patient"] = [u.split("|")[1].split("::")[1] for u in units232]
T232["patient_key"] = "GSE232240::" + T232.patient
T232["phase"] = [u.split("|")[2] for u in units232]; T232["timepoint"] = T232.phase
T232["tissue_class"] = "tumour"; T232["cancer_type"] = "HNSCC"
for c in ("TNK", "CD4", "CD8"): T232["n_" + c] = cnt2[c].reindex(units232).astype(int).to_numpy()
resp = meta.groupby("patient").response.agg(lambda s: s.unique()[0] if s.nunique() == 1 else "CONFLICT")
assert not resp.eq("CONFLICT").any()
r = T232.patient.map(resp).map({"RE": "R", "NR": "NR"})
# amendment 5: Pat04 received nivolumab alone and was excluded from every response analysis by the authors
T232["resp_path"] = np.where(T232.patient.eq("Pat04"), None, r)
T232["resp_path_sens"] = T232["resp_path"]; T232["resp_img"] = None
T232["mandard_score"] = np.nan; T232["tumor_cell_remain"] = np.nan; T232["prognosis"] = ""; T232["treatment_group"] = ""
run = meta.groupby(["patient", "timepoint"]).seq_run.agg(lambda s: ",".join(sorted(s.unique())))
T232["seq_run"] = [run.get((p, t), "") for p, t in zip(T232.patient, T232.phase)]
# amendment 7(b): the two eligible pairs whose timepoints sit in different sequencing runs
T232["cross_run_pair"] = T232.patient.isin(["Pat17", "Pat22"])
# amendment 7(c): batch-matched set = patients whose baseline unit is in a run holding both RE and NR
base_run = {p: run.get((p, "pre"), "") for p in T232.patient.unique()}
T232["batch_matched"] = ~T232.patient.map(base_run).isin(["GCF-6031", "GCF-6013"])
say("GSE232240 units", nU2)

# ================================================================ floor, eligibility, outputs on the full panel
T = pd.concat([T314, T232])
T["pass_cells"] = (T.n_TNK >= FLOOR["TNK"]) & (T.n_CD4 >= FLOOR["CD4"]) & (T.n_CD8 >= FLOOR["CD8"])
T["source_units_passing"] = T.groupby("source").pass_cells.transform("sum")
T["pass_source"] = T.source_units_passing >= MIN_UNITS_PER_SOURCE
T["eligible_primary"] = T.pass_cells & T.pass_source
T.index.name = "unit"
T.to_csv(out / "new_units_private.tsv.gz", sep="\t")

units = np.concatenate([R314["units"].to_numpy(), R232["units"].to_numpy()])
Z = {}
for c in COMPS:
    S = np.vstack([R314["SUM"][c], R232["SUM"][c]]); D = np.vstack([R314["DET"][c], R232["DET"][c]])
    N = np.concatenate([R314["NC"][c], R232["NC"][c]]); n = np.maximum(N, 1)[:, None]
    mean = S / n; det = D / n
    absent = np.vstack([np.tile(~R314["present"], (len(R314["units"]), 1)), np.tile(~R232["present"], (len(R232["units"]), 1))])
    mean[absent] = np.nan; det[absent] = np.nan
    Z["mean_" + c] = mean.astype(np.float32); Z["det_" + c] = det.astype(np.float32); Z["ncells_" + c] = N
np.savez_compressed(out / "new_unit_compartment_expression_private.npz", units=units, genes=PANEL, **Z)

E = T[T.eligible_primary]
summ = {}
for s, d in E.groupby("source"):
    pts = d.groupby("patient_key")
    paired = int((pts.phase.nunique() == 2).sum())
    summ[s] = dict(units_total=int((T.source == s).sum()), units_eligible=len(d), patients=int(d.patient_key.nunique()),
                   paired_patients=paired,
                   resp_path=d.drop_duplicates("patient_key").resp_path.value_counts().to_dict(),
                   resp_img=d.drop_duplicates("patient_key").resp_img.value_counts().to_dict())
crosstab = pd.crosstab(T314.drop_duplicates("patient").set_index("patient").resp_path.fillna("NA"),
                       T314.drop_duplicates("patient").set_index("patient").resp_path_sens.fillna("NA"))
json.dump(dict(
    panel_genes=int(nG),
    panel_genes_present={"GSE314906": int(present314.sum()), "GSE232240": int(present232.sum()),
                         "both": int((present314 & present232).sum())},
    median_fraction_of_cell_counts_on_panel_genes={"GSE314906": R314["panel_frac_median"], "GSE232240": R232["panel_frac_median"]},
    gse314906_duplicated_raw_symbols=int(dup.sum()),
    floor=FLOOR, min_units_per_source=MIN_UNITS_PER_SOURCE, by_source=summ,
    gse314906_mandard_vs_residual_crosstab={str(k): {str(kk): int(vv) for kk, vv in v.items()} for k, v in crosstab.to_dict().items()},
    compartments_from="depositor labels: GSE314906 cell_type_correct=='T' with subtype CD8_* -> CD8, CD4_*/Treg* -> CD4; "
                      "GSE232240 cell_type CD8/CD4; T/NK = cell_type_correct=='T' (GSE314906) or CD8+CD4+NK (GSE232240)",
    normalisation="CP10K over the panel genes present in the source, then log1p, per cell; unit value is the arithmetic mean "
                  "over the unit's cells of that compartment; absent panel genes are NaN",
    seconds=int(time.time() - t0)), open(out / "receipt_60.json", "w"), indent=1, default=str)
print(json.dumps(summ, indent=1, default=str)); say("DONE")
