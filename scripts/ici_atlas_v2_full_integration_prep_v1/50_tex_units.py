"""Unit table for the Tex-anchored analysis (pre-registration: docs/ICI_ATLAS_V2_TEX_ANCHOR_PREREG_20261212.md).
Unit = patient x timepoint x tissue class. Writes per-unit state counts and compartment denominators (T/NK fine labels v1),
the broad composition (v3 consensus), the exploratory myeloid / B proxies with their matched-gene null, the harmonised
response and phase, and the eligibility flags. No test is computed here and no effect size is printed.
usage: 50_tex_units.py QC_DIR CELL_SCOPE CONSENSUS FINE_LABELS OUT_DIR [--min-tnk 200] [--min-cd4 100] [--min-cd8 100]
                       [--min-units-per-source 5] [--min-myeloid 50] [--gene-null-pairs 1000]"""
import os, json, argparse, time
from pathlib import Path
p = argparse.ArgumentParser(); p.add_argument("qc"); p.add_argument("scope"); p.add_argument("cons"); p.add_argument("fine"); p.add_argument("out")
p.add_argument("--min-tnk", type=int, default=200); p.add_argument("--min-cd4", type=int, default=100); p.add_argument("--min-cd8", type=int, default=100)
p.add_argument("--min-units-per-source", type=int, default=5); p.add_argument("--min-myeloid", type=int, default=50)
p.add_argument("--gene-null-pairs", type=int, default=1000); p.add_argument("--seed", type=int, default=20261212)
a = p.parse_args()
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "8"
import numpy as np, pandas as pd, scipy.sparse as sp
qc, out = Path(a.qc), Path(a.out); out.mkdir(parents=True, exist_ok=True); t0 = time.time(); rng = np.random.default_rng(a.seed)
say = lambda *m: print(*m, round(time.time() - t0), "s", flush=True)

# ---- pre-registered harmonisation tables (fixed before any effect size was read)
RESP = {"GSE206325": {"anti-PD1_R": "R", "anti-PD1_NR": "NR"}, "GSE266919": {"R": "R", "NR": "NR"},
        "GSE246613": {"R": "R", "R1": "R", "R2": "R", "NR": "NR"}, "GSE241934": {"pCR": "R", "MPR": "R", "non-MPR": "NR"},
        "GSE200996": {"High": "R", "Low": "NR", "Medium": "ordinal_only"},
        "GSE315928": {"Responder": "R", "Nonresponder": "NR"}}
ENDPOINT = {"GSE241934": "pathological", "GSE200996": "pathological",
            "GSE206325": "imaging_clinical", "GSE246613": "imaging_clinical", "GSE266919": "imaging_clinical", "GSE315928": "imaging_clinical"}
ORDINAL = {"GSE200996": {"Low": 0, "Medium": 1, "High": 2}}
PRE = {"pre", "Pre", "Pre-treatment", "Base", "Baseline", "B"}
POST = {"post", "post2", "Post", "Post-treatment", "PD1", "RTPD1", "W2", "W4", "M3"}
PROG = {"Progression"}
STAGE_NOT_TIMEPOINT = {"GSE236581"}          # I/II/III/IV is clinical stage, not a treatment timepoint
TISSUE_UNVERIFIED_ONLY = {"GSE315928"}       # no tissue field; secondary tier only
STATES = {"CD8_Tex": "CD8", "CD8_Tex_GZMK": "CD8", "CD8_Tem_GZMK": "CD8", "CD4_Treg": "CD4", "CD4_Tph/Th1-CXCL13": "CD4", "CD4_Tcm/Tm": "CD4", "CD4_Tfh": "CD4"}
MREG = ("LAMP3", "CCR7"); MYE_SINGLE = ("CXCL9", "CXCL10", "LAMP3", "CCR7")

# ---- cells
C = pd.read_csv(a.scope, sep="\t", dtype={"cell_uid": str}, keep_default_na=False, na_values=[""],
                usecols=["cell_uid", "source", "shard", "pointer", "row_in_pointer", "patient_key", "timepoint", "tissue_class", "response", "capture_scope", "scope"])
C = C[C.scope.ne("excluded")].copy(); C.index = (C.source + "::" + C.shard + "::" + C.cell_uid).to_numpy()
C["patient_key"] = C.patient_key.fillna(C.source + "::unknown_patient")
C["timepoint"] = C.timepoint.fillna("NA"); C["tissue_class"] = C.tissue_class.fillna("unverified"); C["response_raw"] = C.response.fillna("NA")
C["unit"] = C.source + "|" + C.patient_key + "|" + C.timepoint + "|" + C.tissue_class
say("admitted cells", len(C), "units", C.unit.nunique())

K = pd.read_csv(a.cons, sep="\t", index_col=0, usecols=lambda c: c in ("", "Unnamed: 0", "final_broad"))
C["final_broad"] = K.final_broad.reindex(C.index).fillna("NA").to_numpy()
F = pd.read_csv(a.fine, sep="\t", index_col=0, usecols=lambda c: c in ("", "Unnamed: 0", "fine_label", "compartment", "confidence"))
C["fine_label"] = F.fine_label.reindex(C.index).to_numpy(); C["compartment"] = F.compartment.reindex(C.index).to_numpy()
C["confidence"] = F.confidence.reindex(C.index).to_numpy()
say("cells with a fine label", int(C.fine_label.notna().sum()))

# ---- per-unit table
u = C.groupby("unit")
U = pd.DataFrame({"source": u.source.first(), "patient_key": u.patient_key.first(), "timepoint": u.timepoint.first(),
                  "tissue_class": u.tissue_class.first(), "response_raw": u.response_raw.first(),
                  "capture_scope": u.capture_scope.apply(lambda s: s.value_counts().idxmax()), "cells_admitted": u.size()})
ct_broad = pd.crosstab(C.unit, C.final_broad); ct_comp = pd.crosstab(C.unit, C.compartment); ct_fine = pd.crosstab(C.unit, C.fine_label)
hi = C[C.confidence.eq("high")]; ct_fine_hi = pd.crosstab(hi.unit, hi.fine_label); ct_comp_hi = pd.crosstab(hi.unit, hi.compartment)
def col(ct, name):  # a crosstab column as an int Series on U's index, 0 where the category never occurs
    s = ct[name] if name in ct.columns else pd.Series(0, index=ct.index)
    return s.reindex(U.index).fillna(0).astype(int)
for c in ("CD4", "CD8", "NK_ILC", "unconventional_T", "unresolved", "contamination"): U["n_" + c] = col(ct_comp, c)
for c in ("CD4", "CD8"): U["n_hi_" + c] = col(ct_comp_hi, c)
U["n_TNK"] = U[["n_CD4", "n_CD8", "n_NK_ILC", "n_unconventional_T", "n_unresolved", "n_contamination"]].sum(1)
for b in ("Myeloid", "B", "Plasma", "Epi", "Fib", "Endo", "Mast"): U["broad_" + b] = col(ct_broad, b)
for s in STATES: U["n_" + s] = col(ct_fine, s)
for s in STATES: U["n_hi_" + s] = col(ct_fine_hi, s)
U["n_CD8_Tex_union"] = U["n_CD8_Tex"] + U["n_CD8_Tex_GZMK"]

# ---- harmonised response / phase / endpoint
U["response"] = [RESP.get(s, {}).get(r, "NA") for s, r in zip(U.source, U.response_raw)]
U["endpoint_family"] = [ENDPOINT.get(s, "NA") if rr != "NA" else "NA" for s, rr in zip(U.source, U.response)]
U["response_ordinal"] = [ORDINAL.get(s, {}).get(r, np.nan) for s, r in zip(U.source, U.response_raw)]
U["phase"] = ["NA" if s in STAGE_NOT_TIMEPOINT else ("pre" if t in PRE else "post" if t in POST else "progression" if t in PROG else "NA")
              for s, t in zip(U.source, U.timepoint)]

# ---- eligibility (pre-registered)
U["pass_tissue"] = U.tissue_class.eq("tumour")
U["pass_cells"] = (U.n_TNK >= a.min_tnk) & (U.n_CD4 >= a.min_cd4) & (U.n_CD8 >= a.min_cd8)
pre_ok = U.pass_tissue & U.pass_cells
U["source_units_passing"] = U.source.map(pre_ok.groupby(U.source).sum()).astype(int)
U["pass_source"] = U.source_units_passing >= a.min_units_per_source
U["eligible_primary"] = pre_ok & U.pass_source
U["eligible_secondary_tissue_unverified"] = (~U.pass_tissue) & U.tissue_class.eq("unverified") & U.source.isin(TISSUE_UNVERIFIED_ONLY) & U.pass_cells

# ---- exploratory myeloid / B proxies on the eligible units (point estimates + matched-gene null for mregDC)
P = pd.read_csv(qc / "tables" / "gene_panel_v2.tsv", sep="\t"); sym = P.gene_symbol.astype(str).to_numpy(); n_panel = len(P)
mye = C[C.final_broad.eq("Myeloid") & C.unit.isin(U.index[U.eligible_primary])]
say("myeloid cells in eligible units", len(mye))
def load(ptr):
    d = qc / "counts_panel" / ptr; ip = np.load(d / "indptr.npy")
    return sp.csr_matrix((np.load(d / "data.npy", mmap_mode="r"), np.load(d / "indices.npy", mmap_mode="r").astype(np.int32), ip), shape=(len(ip) - 1, n_panel))
Ms, ob = [], []
for ptr, d in mye.groupby("pointer", sort=False): Ms.append(load(ptr)[d.row_in_pointer.to_numpy()]); ob.append(d)
if Ms:
    M = sp.vstack(Ms, format="csc"); mob = pd.concat(ob); del Ms
    code, uq = pd.factorize(mob.unit.to_numpy()); nU = len(uq); size = np.bincount(code, minlength=nU).astype(float)
    det = lambda j: np.asarray((M[:, j] > 0).todense()).ravel()
    det_rate = np.asarray((M > 0).sum(0)).ravel() / M.shape[0]
    PR = pd.DataFrame(index=uq)
    PR["n_myeloid"] = size.astype(int)
    for g in MYE_SINGLE:
        j = np.flatnonzero(sym == g)
        PR["mye_frac_" + g] = (np.bincount(code, weights=det(j[0]), minlength=nU) / size).round(5) if len(j) else np.nan
    ja, jb = [np.flatnonzero(sym == g) for g in MREG]
    if len(ja) and len(jb):
        dp = det(ja[0]) & det(jb[0]); PR["mye_frac_mregDC_LAMP3_CCR7"] = (np.bincount(code, weights=dp.astype(float), minlength=nU) / size).round(5)
        ra, rb = det_rate[ja[0]], det_rate[jb[0]]
        cand_a = np.flatnonzero((det_rate >= ra * 0.7) & (det_rate <= ra * 1.3)); cand_b = np.flatnonzero((det_rate >= rb * 0.7) & (det_rate <= rb * 1.3))
        bad = set(ja.tolist() + jb.tolist()) | set(np.flatnonzero(np.isin(sym, MYE_SINGLE)).tolist())
        cand_a = np.array([x for x in cand_a if x not in bad]); cand_b = np.array([x for x in cand_b if x not in bad])
        npair = min(a.gene_null_pairs, len(cand_a) * len(cand_b)) if len(cand_a) and len(cand_b) else 0
        null = np.full((nU, npair), np.nan, np.float32)
        for t in range(npair):
            ia, ib = int(rng.choice(cand_a)), int(rng.choice(cand_b))
            null[:, t] = np.bincount(code, weights=(det(ia) & det(ib)).astype(float), minlength=nU) / size
        np.save(out / "mregdc_gene_null_private.npy", null); pd.Series(uq).to_csv(out / "mregdc_gene_null_units.txt", index=False, header=False)
        say("mregDC matched-gene null pairs", npair, "candidates", len(cand_a), len(cand_b))
    U = U.join(PR)
U["myeloid_estimable"] = U.get("n_myeloid", pd.Series(0, index=U.index)).fillna(0).ge(a.min_myeloid)
U["broad_B_plasma_frac"] = ((U.broad_B + U.broad_Plasma) / U.cells_admitted).round(5)

# ---- write
U = U.sort_values(["source", "patient_key", "timepoint"])
U.to_csv(out / "tex_units_private.tsv.gz", sep="\t")
pub = U[U.eligible_primary].groupby(["source", "capture_scope", "endpoint_family"]).agg(
    units=("n_TNK", "size"), patients=("patient_key", "nunique"), median_TNK=("n_TNK", "median"),
    median_CD4=("n_CD4", "median"), median_CD8=("n_CD8", "median"), R=("response", lambda s: int((s == "R").sum())),
    NR=("response", lambda s: int((s == "NR").sum())), pre=("phase", lambda s: int((s == "pre").sum())), post=("phase", lambda s: int((s == "post").sum())))
pub.to_csv(out / "tex_units_summary.tsv", sep="\t"); print(pub.to_string(), flush=True)
E = U[U.eligible_primary]
ph = E[E.phase.isin(["pre", "post"])].groupby(["source", "patient_key"]).phase.nunique()
paired = ph[ph > 1]
rc = dict(admitted_cells=int(len(C)), units_total=int(len(U)), eligible_units=int(E.eligible_primary.sum()),
          eligible_patients=int(E.patient_key.nunique()), eligible_sources=int(E.source.nunique()),
          dropped_by_tissue=int((~U.pass_tissue).sum()), dropped_by_cells=int((U.pass_tissue & ~U.pass_cells).sum()),
          dropped_by_source_floor=int((U.pass_tissue & U.pass_cells & ~U.pass_source).sum()),
          response_patients=int(E[E.response.isin(["R", "NR"])].patient_key.nunique()),
          response_patients_by_family={k: int(v) for k, v in E[E.response.isin(["R", "NR"])].groupby("endpoint_family").patient_key.nunique().items()},
          ordinal_only_patients=int(E[E.response.eq("ordinal_only")].patient_key.nunique()),
          paired_patients=int(len(paired)), paired_by_source={k: int(v) for k, v in paired.groupby(level=0).size().items()},
          myeloid_estimable_units=int((E.myeloid_estimable).sum()), secondary_units=int(U.eligible_secondary_tissue_unverified.sum()),
          thresholds=dict(min_tnk=a.min_tnk, min_cd4=a.min_cd4, min_cd8=a.min_cd8, min_units_per_source=a.min_units_per_source, min_myeloid=a.min_myeloid),
          seed=a.seed, seconds=int(time.time() - t0))
json.dump(rc, open(out / "receipt.json", "w"), indent=1); print(json.dumps(rc, indent=1), flush=True)
say("DONE")
