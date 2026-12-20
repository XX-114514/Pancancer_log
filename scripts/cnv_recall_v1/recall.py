"""CNV recall v1 (2026-12-20). Per unit: infercnvpy profiles, arm-level calls calibrated on held-out reference
cells, CNV subclones (Leiden on CNV PCA), and a cell call that needs both cell-level and subclone-level evidence.
Reference = immune/stromal cells of the unit (v1 lineage, excluding scATOMIC-tumour clusters which v1 already
moved to candidates). If < 100 own reference cells: borrow from other units of the same patient, then of the
same source (capped at 600), recorded in ref_source. Usage: recall.py <task_index> <n_tasks>"""
import sys, json, zarr, numpy as np, pandas as pd, scipy.sparse as sp, anndata as ad, scanpy as sc, infercnvpy as cnv
from pathlib import Path
W = Path("${PANCANCER_DATA4}")
Z = W / "from_WEHI_20261107/zarr/integration_v2.zarr"
GP = W / "Pan-cancer/python/PanCancer/Project_v1/Data/scripts/hg38_gencode_v27.txt"
OUT = W / "cnv_recall_20261220/units"
CEN = {"1":123.4,"2":93.9,"3":90.9,"4":50.0,"5":48.8,"6":59.8,"7":60.1,"8":45.2,"9":43.0,"10":39.8,"11":53.4,"12":35.5,
       "13":17.7,"14":17.2,"15":19.0,"16":36.8,"17":25.1,"18":18.5,"19":26.2,"20":28.1,"21":12.0,"22":15.0}
ACRO = {"13","14","15","21","22"}
WIN, STEP = 100, 10
task, ntask = int(sys.argv[1]), int(sys.argv[2])
d = pd.read_pickle(W / "cnv_audit_20261220/joined2.pkl")
d = d[["cell_id","source","unit_id","patient_id","lineage","infercnv_group","malignancy_call","scATOMIC_pred"]].copy()
d["unit_id"] = d.unit_id.astype(str); d["row"] = np.arange(len(d))
d["is_ref"] = d.lineage.isin(["immune","stromal"]).values
d["is_obs"] = d.lineage.astype(str).str.startswith("candidate").values
units = sorted(d.unit_id[d.is_obs].unique())
mine = [u for i, u in enumerate(units) if i % ntask == task]
if len(sys.argv) > 3: mine = [l.split("\t")[1] for l in open(sys.argv[3]).read().split("\n") if l]; OUT = OUT.parent / "pilot_units"; OUT.mkdir(exist_ok=True)
g = zarr.open(str(Z), "r"); ip = g["layers/counts/indptr"]; IND = g["layers/counts/indices"]; DAT = g["layers/counts/data"]
var = g["var/_index"][:]
gp = pd.read_csv(GP, sep="\t", header=None, usecols=[0,1,2,3], names=["g","chromosome","start","end"]).drop_duplicates("g").set_index("g")
gp = gp[gp.chromosome.isin([f"chr{c}" for c in CEN])]
# immune-specific clustered loci that mimic CNVs against an immune reference (masked; hg38, Mb)
MASK = [("chr6", 28.5, 33.5, "MHC"), ("chr14", 105.5, 107.0, "IGH"), ("chr2", 88.8, 90.3, "IGK"), ("chr22", 22.0, 22.95, "IGL"),
        ("chr14", 21.6, 22.6, "TRA"), ("chr7", 142.2, 142.9, "TRB"), ("chr7", 38.2, 38.4, "TRG")]
for c_, a_, b_, _ in MASK:
    gp = gp[~((gp.chromosome == c_) & (gp.start / 1e6 > a_) & (gp.start / 1e6 < b_))]
keep = np.isin(var, gp.index)
rng = np.random.default_rng(31)
def load(rows):
    rows = np.sort(rows); out = []
    # read contiguous runs
    brk = np.where(np.diff(rows) != 1)[0] + 1
    for run in np.split(rows, brk):
        lo, hi = run[0], run[-1] + 1; p = ip[lo:hi + 1]
        ind = IND[p[0]:p[-1]]; dat = DAT[p[0]:p[-1]]
        out.append(sp.csr_matrix((dat, ind, p - p[0]), shape=(hi - lo, len(var))))
    return sp.vstack(out).tocsr()[:, keep].astype(np.float32), rows
for u in mine:
    f = OUT / (u.replace("/", "_").replace("|", "__").replace(":", "_") + ".tsv.gz")
    if f.exists(): continue
    x = d[d.unit_id == u]; info = {"unit": u, "cells": len(x), "obs": int(x.is_obs.sum())}
    ref_rows = x.row[x.is_ref].values; info["own_ref"] = len(ref_rows); src = "own"
    if len(ref_rows) < 100:
        p = d[(d.patient_id == x.patient_id.iloc[0]) & (d.source == x.source.iloc[0]) & (d.unit_id != u) & d.is_ref]
        if len(p) >= 100 - len(ref_rows): src = "patient"
        else:
            p = d[(d.source == x.source.iloc[0]) & (d.unit_id != u) & d.is_ref]; src = "source" if len(p) else "none"
        if len(p):
            ref_rows = np.r_[ref_rows, rng.choice(p.row.values, min(600, len(p)), replace=False)]
    info["ref_source"] = src; info["ref_cells"] = len(ref_rows)
    obs_rows = x.row[x.is_obs].values
    if len(ref_rows) < 100 or len(obs_rows) < 20:
        info["status"] = "not_evaluable"
        pd.DataFrame({"cell_id": x.cell_id[x.is_obs].values, "call": "not_evaluable"}).to_csv(f, sep="\t", index=False)
        print(json.dumps(info), flush=True); continue
    if len(ref_rows) > 2000: ref_rows = rng.choice(ref_rows, 2000, replace=False)
    rows = np.r_[obs_rows, ref_rows]
    X, srt = load(rows)
    cid = d.cell_id.values[srt]; isref = np.isin(srt, ref_rows)
    A = ad.AnnData(X, obs=pd.DataFrame(index=pd.Index(cid).astype(str)))
    A.obs_names_make_unique()
    A.var_names = var[keep]; A.var = gp.loc[A.var_names, ["chromosome","start","end"]]
    sc.pp.filter_genes(A, min_cells=10); sc.pp.normalize_total(A, target_sum=1e4); sc.pp.log1p(A)
    ctl = isref & (rng.random(len(A)) < .25)
    A.obs["grp"] = np.where(ctl, "control", np.where(isref, "reference", "obs"))
    cnv.tl.infercnv(A, reference_key="grp", reference_cat=["reference"], window_size=WIN, step=STEP, n_jobs=2)
    M = A.obsm["X_cnv"]; M = M.toarray() if sp.issparse(M) else np.asarray(M)
    chpos = A.uns["cnv"]["chr_pos"]; keys = sorted(chpos, key=lambda k: chpos[k]); bnd = [chpos[k] for k in keys] + [M.shape[1]]
    arms, cols = [], []
    for k, s, e in zip(keys, bnd[:-1], bnd[1:]):
        c = k.replace("chr", ""); gg = np.sort(A.var.start[A.var.chromosome == k].values) / 1e6
        mid = np.minimum(np.arange(e - s) * STEP + WIN // 2, len(gg) - 1); pos = gg[mid]
        for arm, m in (("p", pos < CEN[c]), ("q", pos >= CEN[c])):
            if (c in ACRO and arm == "p") or m.sum() < 3: continue
            arms.append(c + arm); cols.append(M[:, s:e][:, m].mean(1))
    V = np.column_stack(cols); C = V[A.obs.grp.values == "control"]
    lo, hi = np.quantile(C, .005, 0), np.quantile(C, .995, 0)
    alt = (V > hi) | (V < lo); na = alt.sum(1)
    k = int(max(2, np.quantile(na[A.obs.grp.values == "control"], .99) + 1))
    cnv.tl.pca(A); cnv.pp.neighbors(A); cnv.tl.leiden(A, resolution=1.0)
    cl = A.obs.cnv_leiden.astype(str).values; isobs = A.obs.grp.values == "obs"
    # subclone signature: arms altered in the same direction in >= 50% of a cluster's cells (control rate per arm
    # and direction is 0.5% by construction); clusters with >= 20% reference cells or < 10 cells carry none
    gain, loss = V > hi, V < lo
    up = pd.DataFrame(gain).groupby(cl).mean(); dn = pd.DataFrame(loss).groupby(cl).mean()
    refc = pd.Series(~isobs).groupby(cl).mean(); ncl = pd.Series(cl).value_counts()
    sig, nsig, sigm = {}, {}, {}
    for c_ in up.index:
        ok = refc[c_] < .2 and ncl[c_] >= 10
        su = [j for j in range(len(arms)) if up.loc[c_, j] >= .5] if ok else []
        sd_ = [j for j in range(len(arms)) if dn.loc[c_, j] >= .5] if ok else []
        sig[c_] = ",".join([arms[j] + "+" for j in su] + [arms[j] + "-" for j in sd_]); nsig[c_] = len(su) + len(sd_); sigm[c_] = (su, sd_)
    carried = np.zeros(len(cl), int)
    for c_, (su, sd_) in sigm.items():
        m = cl == c_
        if su: carried[m] += gain[m][:, su].sum(1)
        if sd_: carried[m] += loss[m][:, sd_].sum(1)
    cn = pd.Series(cl).map(nsig).values.astype(int)
    altered = pd.Series(nsig) >= 1
    call = np.select([(cn >= 1) & (carried >= np.maximum(1, np.ceil(cn / 2))), (cn >= 1) | (na >= k), na < max(1, k - 1)],
                     ["cnv_high", "cnv_low", "cnv_negative"], "indeterminate")
    R = pd.DataFrame({"cell_id": A.obs_names, "n_arms": na, "cnv_cluster": cl, "cluster_n_sig": cn, "carried_sig": carried,
                      "cluster_signature": pd.Series(cl).map(sig).values, "call": call})[isobs]
    R.to_csv(f, sep="\t", index=False)
    info.update(status="done", k=k, arms=len(arms), control_cells=int(ctl.sum()), control_pos=float((na[A.obs.grp.values=="control"] >= k).mean()),
                clusters_altered=int(altered.sum()), calls=R.call.value_counts().to_dict())
    print(json.dumps(info), flush=True)
