"""Pilot paired test: change of CoVarNet module activity from before to on/after ICI within the same patient.
Activity = H column-normalised to sum 1 per unit (share of the unit's total module activity).
Contrasts (pre-specified): GSE246613 Base -> PD1; GSE286827 pre -> post; GSE236581 I -> II.
Sensitivity contrasts: GSE246613 Base -> RTPD1; GSE236581 I -> last available stage.
Inference: sign-flip permutation within patients (10,000), per source and for the equal-weight mean of source means; BH over modules.
No model standard errors are used. A module counts as a treatment effect only if >= 2 sources agree in sign with per-source p < 0.05.
With --raw-rows the input rows are used as given (no column normalisation): for node frequencies, which are already within-parent shares.
usage: 13_pilot_paired_test.py H_TSV UNIT_METADATA OUT_DIR [--perm 10000] [--raw-rows]"""
import argparse, json
from pathlib import Path
import numpy as np, pandas as pd
p = argparse.ArgumentParser(); p.add_argument("H"); p.add_argument("meta"); p.add_argument("out"); p.add_argument("--perm", type=int, default=10000)
p.add_argument("--seed", type=int, default=20261210); p.add_argument("--raw-rows", action="store_true"); a = p.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True); rng = np.random.default_rng(a.seed)
H = pd.read_csv(a.H, sep="\t", index_col=0); H.columns = H.columns.str.replace("^unit:", "", regex=True)
if H.shape[0] > H.shape[1]: H = H.T                                          # modules x units
if not a.raw_rows: H = H / H.sum(0)
U = pd.read_csv(a.meta, sep="\t", index_col=0, dtype=str, keep_default_na=False)
dropped_units = sorted(set(U.index) - set(H.columns)); U = U.loc[U.index.isin(H.columns)]   # all-zero units are dropped by the fit
CON = {"main": {"GSE246613": ("Base", "PD1"), "GSE286827": ("pre", "post"), "GSE236581": ("I", "II")},
       "sens": {"GSE246613": ("Base", "RTPD1"), "GSE236581": ("I", "LAST")}}
ORDER = {"GSE236581": ["I", "II", "III", "IV"]}
def deltas(src, t0, t1):
    u = U[U.source == src]; rows = []
    for pt, d in u.groupby("patient"):
        tp = dict(zip(d.timepoint, d.index))
        if t1 == "LAST":
            later = [t for t in ORDER[src][1:] if t in tp]; t1x = later[-1] if later else None
        else: t1x = t1
        if t0 in tp and t1x in tp: rows.append((pt, H[tp[t1x]] - H[tp[t0]]))
    return pd.DataFrame({pt: v for pt, v in rows}).T if rows else pd.DataFrame(columns=H.index)
def flip_p(D):
    x = D.to_numpy(); obs = x.mean(0); s = rng.choice([-1.0, 1.0], size=(a.perm, x.shape[0])); null = s @ x / x.shape[0]
    return obs, (1 + (np.abs(null) >= np.abs(obs) - 1e-15).sum(0)) / (a.perm + 1)
def bh(pv):
    pv = np.asarray(pv); o = np.argsort(pv); q = pv[o] * len(pv) / np.arange(1, len(pv) + 1); q = np.minimum.accumulate(q[::-1])[::-1]; r = np.empty_like(q); r[o] = np.minimum(q, 1); return r
res, summ = [], {}
for name, con in CON.items():
    Ds = {s: deltas(s, *tt) for s, tt in con.items()}
    for s, D in Ds.items():
        if len(D) < 3: continue
        m, pv = flip_p(D)
        for k, mod in enumerate(H.index): res.append(dict(contrast=name, source=s, t0=con[s][0], t1=con[s][1], patients=len(D), module=mod, mean_delta=m[k], perm_p=pv[k]))
    use = {s: D for s, D in Ds.items() if len(D) >= 3}
    if use:   # equal-weight mean of per-source means; joint sign flips inside every source
        X = {s: D.to_numpy() for s, D in use.items()}; obs = np.mean([x.mean(0) for x in X.values()], 0)
        null = np.mean([rng.choice([-1.0, 1.0], size=(a.perm, x.shape[0])) @ x / x.shape[0] for x in X.values()], 0)
        pj = (1 + (np.abs(null) >= np.abs(obs) - 1e-15).sum(0)) / (a.perm + 1)
        for k, mod in enumerate(H.index): res.append(dict(contrast=name, source="ALL_equal_weight", t0="", t1="", patients=sum(len(D) for D in use.values()), module=mod, mean_delta=obs[k], perm_p=pj[k]))
R = pd.DataFrame(res); R["bh_q"] = R.groupby(["contrast", "source"]).perm_p.transform(bh)
R.to_csv(out/"paired_module_change.tsv", sep="\t", index=False)
per = R[(R.contrast == "main") & (R.source != "ALL_equal_weight")]
cons = per.assign(sig=per.perm_p < 0.05, sign=np.sign(per.mean_delta)).groupby("module").apply(
    lambda d: pd.Series(dict(sources=len(d), sig_up=int((d.sig & (d.sign > 0)).sum()), sig_down=int((d.sig & (d.sign < 0)).sum()),
                             same_sign_up=int((d.sign > 0).sum()), same_sign_down=int((d.sign < 0).sum()))), include_groups=False)
cons["treatment_effect_rule"] = np.where(cons.sig_up >= 2, "up", np.where(cons.sig_down >= 2, "down", "none"))
cons.to_csv(out/"direction_consistency_main.tsv", sep="\t"); print(cons.to_string()); print(R[R.source == "ALL_equal_weight"].sort_values("perm_p").head(10).to_string())
json.dump(dict(dropped_units_not_in_H=dropped_units, perm=a.perm, contrasts=CON, modules=int(H.shape[0]), units=int(H.shape[1])), open(out/"receipt.json", "w"), indent=1)
