"""CoVarNet pilot, response follow-up (pre-registered 2026-12-10 before running).
Primary: does the paired CM04 change (post - pre, main contrasts) differ between responders and non-responders?
Statistic per source: mean(delta | R) - mean(delta | NR); joint: equal-weight mean over sources.
p: response labels permuted within source (10,000). Secondary: all modules (BH), baseline and post activity, GSE236581 CR vs non-CR.
With --raw-rows the input rows are used as given (no column normalisation).
usage: 15_pilot_response.py H.tsv unit_metadata.tsv clinical_manifest_units.tsv OUTDIR [--primary CM04] [--raw-rows]"""
import argparse, json, os, re, numpy as np, pandas as pd
p = argparse.ArgumentParser(); [p.add_argument(x) for x in ("H", "meta", "manifest", "out")]
p.add_argument("--primary", default="CM04"); p.add_argument("--perm", type=int, default=10000); p.add_argument("--seed", type=int, default=20261210)
p.add_argument("--raw-rows", action="store_true"); a = p.parse_args()
os.makedirs(a.out, exist_ok=True); rng = np.random.default_rng(a.seed)
H = pd.read_csv(a.H, sep="\t", index_col=0); H.columns = [c.replace("unit:", "", 1) for c in H.columns]
if not a.raw_rows: H = H / H.sum(0)
U = pd.read_csv(a.meta, sep="\t", index_col=0, dtype=str, keep_default_na=False); U = U.loc[U.index.isin(H.columns)]
M = pd.read_csv(a.manifest, sep="\t", dtype=str, keep_default_na=False)
CON = {"GSE246613": ("Base", "PD1"), "GSE286827": ("pre", "post"), "GSE236581": ("I", "II")}
def lab(r):
    b = re.search(r"binary=(\w+)", r.response_raw)
    x = b.group(1) if b else r.response
    return {"R": "R", "NR": "NR", "responder": "R", "non-responder": "NR"}.get(x, "")
M = M[M.source.isin(CON)]; M["bin"] = M.apply(lab, axis=1); M["cr"] = np.where(M.response.eq("CR"), "R", "NR")
pat = M.groupby(["source", "patient"]).agg(bin=("bin", lambda s: "|".join(sorted(set(s) - {""}))), cr=("cr", "first"), raw=("response", "first")).reset_index()
assert not pat.bin.str.contains(r"\|").any(), "conflicting labels"
pat["key"] = pat.source + "::" + pat.patient.str.split("::").str[-1]
rows, unlabelled = [], []
for s, (t0, t1) in CON.items():
    u = U[U.source.eq(s)]
    for pt, g in u.groupby("patient"):
        tp = dict(zip(g.timepoint, g.index)); lr = pat[pat.key.eq(s + "::" + pt.split("::")[-1])]
        if lr.empty: unlabelled.append(pt); continue
        for m in H.index:
            rows.append(dict(source=s, patient=pt, module=m, resp=lr.bin.iat[0], cr=lr.cr.iat[0],
                             pre=H.at[m, tp[t0]] if t0 in tp else np.nan, post=H.at[m, tp[t1]] if t1 in tp else np.nan))
D = pd.DataFrame(rows); D["delta"] = D.post - D.pre
D.to_csv(f"{a.out}/patient_module_activity_private.tsv", sep="\t", index=False)
def test(d, value, label):
    d = d.dropna(subset=[value]); d = d[d[label].isin(["R", "NR"])]
    per, perm = {}, []
    for s, g in d.groupby("source"):
        y = g[value].to_numpy(); r = g[label].eq("R").to_numpy()
        if r.sum() < 2 or (~r).sum() < 2: continue
        obs = y[r].mean() - y[~r].mean()
        null = np.array([(lambda q: y[q].mean() - y[~q].mean())(rng.permutation(r)) for _ in range(a.perm)])
        per[s] = dict(nR=int(r.sum()), nNR=int((~r).sum()), diff=obs, p=(1 + (np.abs(null) >= abs(obs)).sum()) / (a.perm + 1)); perm.append((obs, null))
    if perm:
        o = np.mean([x[0] for x in perm]); n = np.mean([x[1] for x in perm], axis=0)
        per["ALL_equal_weight"] = dict(nR=sum(v["nR"] for v in per.values()), nNR=sum(v["nNR"] for v in per.values()), diff=o, p=(1 + (np.abs(n) >= abs(o)).sum()) / (a.perm + 1))
    return per
out = []
for m in H.index:
    for value in ("delta", "pre", "post"):
        for label in ("resp", "cr"):
            d = D[D.module.eq(m)]
            if label == "cr": d = d[d.source.eq("GSE236581")]
            for s, v in test(d, value, label).items(): out.append(dict(module=m, value=value, label=label, source=s, **v))
R = pd.DataFrame(out)
from statsmodels.stats.multitest import multipletests
for (v, l, s), g in R.groupby(["value", "label", "source"]): R.loc[g.index, "bh_q_across_modules"] = multipletests(g.p, method="fdr_bh")[1]
R.to_csv(f"{a.out}/response_tests.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(R[R.module.eq(a.primary)].round(4).to_string())
print(R[R.value.eq("delta") & R.label.eq("resp") & R.source.eq("ALL_equal_weight")].round(4).to_string())
json.dump(dict(unlabelled_patients=unlabelled, primary=a.primary, perm=a.perm, seed=a.seed, patients=D.groupby("source").patient.nunique().to_dict()), open(f"{a.out}/receipt.json", "w"), indent=1)
