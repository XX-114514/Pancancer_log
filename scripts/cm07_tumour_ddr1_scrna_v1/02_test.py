#!/usr/bin/env python3
"""肿瘤细胞 DDR1 与样本 CD8 份额。用法: 02_test.py RUN [synthetic_effect|synthetic_null|real]"""
import sys, json, hashlib
from pathlib import Path
import numpy as np, pandas as pd, statsmodels.api as sm
RUN = Path(sys.argv[1]); MODE = sys.argv[2]; IN = RUN / "inputs"; OUT = RUN / ("outputs" if MODE == "real" else f"outputs_{MODE}")
cfg = json.loads((RUN / "scripts/config.json").read_text())
if MODE == "real":
    rc = json.loads((RUN / "freeze_receipt.json").read_text())
    for f, h in rc["sha256"].items():
        assert hashlib.sha256((RUN / f).read_bytes()).hexdigest() == h, f"not frozen: {f}"
OUT.mkdir(exist_ok=False)
rng = np.random.default_rng(cfg["seed"])
st = pd.read_csv(IN / "sample_table.tsv", sep="\t", index_col=0); genes = (IN / "genes.txt").read_text().split("\n")
# 部分样本ID含空格(GSE201347), 只按换行切分
samp = (IN / "samples.txt").read_text().split("\n"); assert list(st.index.astype(str)) == samp
gm = np.load(IN / "mean_mal.npy"); gdet = np.load(IN / "det_mal.npy"); gf = np.load(IN / "mean_fib.npy"); gi = {g_: i for i, g_ in enumerate(genes)}
def eligible(d, malcol="mal"):
    e = d.sample_class.isin(cfg["sample_classes"]) & (d[malcol] >= cfg["min_mal"]) & (d.imm >= cfg["min_imm"]) & (d.tcell >= cfg["min_t"])
    if cfg["exclude_ici_at_sampling"]: e &= d.immunotherapy_at_sampling.astype(str).str.lower() != "yes"
    # 同一来源至少 min_per_source 个合格样本, 否则无法做来源内比较
    n = e.groupby(d.gse_id).transform("sum"); return e & (n >= cfg["min_per_source"])
def zwithin(v, grp): return v.groupby(grp).transform(lambda x: (x - x.mean()) / x.std(ddof=0) if x.std(ddof=0) > 0 else x * 0)
def fit(d, x, ycol, extra=()):
    y = np.column_stack([d[ycol].values, (d[cfg["denom"][ycol]] - d[ycol]).values])
    X = pd.concat([x.rename("x"), np.log(d[["mal", "imm"]]).add_prefix("log_")] + [d[e] for e in extra] + [pd.get_dummies(d.gse_id, drop_first=True, dtype=float)], axis=1)
    X = sm.add_constant(X, has_constant="add").astype(float)
    m = sm.GLM(y, X, family=sm.families.Binomial()).fit(scale="X2")
    return m.params["x"], m.bse["x"]
def run(d, x, ycol, label, extra=(), null=True):
    b, se = fit(d, x, ycol, extra)
    perm = []
    for _ in range(cfg["B_perm"]):
        xp = x.groupby(d.gse_id).transform(lambda v: pd.Series(rng.permutation(v.values), index=v.index))
        perm.append(fit(d, xp, ycol, extra)[0])
    perm = np.array(perm); p_perm = (1 + (perm <= b).sum()) / (1 + len(perm))
    out = dict(analysis=label, outcome=ycol, n_samples=len(d), n_sources=d.gse_id.nunique(), n_cancers=d.cancer_type.nunique(), beta=b, se=se, p_perm_neg=p_perm)
    if null:
        pool = d.attrs["null_pool"]; nb = []
        for gname in pool:
            xv = zwithin(pd.Series(gm[d.attrs["rows"], gi[gname]], index=d.index), d.gse_id)
            nb.append(fit(d, xv, ycol, extra)[0])
        nb = np.array(nb); out.update(p_gene_neg=(1 + (nb <= b).sum()) / (1 + len(nb)), null_median=float(np.median(nb)), null_q05=float(np.quantile(nb, .05)), n_null=len(nb))
    return out
st["rows"] = np.arange(len(st))
res = []
for scope, malcol in (("primary", "mal"), ("sens_highconf_malignant", "malhc")):
    d = st[eligible(st, malcol)].copy()
    if scope == "primary": (OUT / "eligibility.json").write_text(json.dumps(dict(n=len(d), sources=int(d.gse_id.nunique()), cancers=d.cancer_type.value_counts().to_dict()), ensure_ascii=False, indent=1))
    rows = d.rows.values
    ddr1 = pd.Series(gm[rows, gi["DDR1"]], index=d.index)
    # 阴性对照池: 恶性细胞均值与检出率最接近 DDR1 的基因
    mu = np.nanmean(gm[rows], 0); dt = np.nanmean(gdet[rows], 0); ok = np.isfinite(mu) & (mu > 0)
    ok[[gi["DDR1"], gi["COL1A1"]]] = False
    f = np.column_stack([(mu - mu[ok].mean()) / mu[ok].std(), (dt - dt[ok].mean()) / dt[ok].std()]); tg = f[gi["DDR1"]]
    dist = np.where(ok, ((f - tg) ** 2).sum(1), np.inf); d.attrs["null_pool"] = [genes[i] for i in np.argsort(dist)[:cfg["K_null"]]]; d.attrs["rows"] = rows
    if MODE.startswith("synthetic"):
        eff = cfg["synthetic_beta"] if MODE == "synthetic_effect" else 0.0
        xz = zwithin(ddr1, d.gse_id); lp = np.log(0.15) + eff * xz + rng.normal(0, 0.3, len(d))
        d["cd8"] = rng.binomial(d.imm.astype(int), 1 / (1 + np.exp(-lp)))
    x = zwithin(ddr1, d.gse_id)
    res.append(run(d, x, "cd8", f"{scope}:DDR1"))
    if scope == "primary":
        for sub, keys in cfg["subgroups"].items():
            dd = d[d.cancer_type.str.contains("|".join(keys), case=False, regex=True)].copy()
            dd = dd[dd.groupby("gse_id").gse_id.transform("size") >= cfg["min_per_source"]]
            if len(dd) >= cfg["min_subgroup"]:
                dd.attrs = d.attrs; dd.attrs["rows"] = dd.rows.values
                res.append(run(dd, zwithin(pd.Series(gm[dd.rows.values, gi["DDR1"]], index=dd.index), dd.gse_id), "cd8", f"subgroup:{sub}"))
            else: res.append(dict(analysis=f"subgroup:{sub}", n_samples=len(dd), note="below min_subgroup; not estimable"))
        if MODE == "real": res.append(run(d.assign(cd8_of_t=d.cd8), x, "cd8_of_t", "secondary:CD8_of_T", null=False))
        dc = d[d.fib >= cfg["min_fib"]].copy(); dc = dc[dc.groupby("gse_id").gse_id.transform("size") >= cfg["min_per_source"]]
        if len(dc) >= cfg["min_subgroup"]:
            col = zwithin(pd.Series(gf[dc.rows.values, gi["COL1A1"]], index=dc.index), dc.gse_id); xd = zwithin(pd.Series(gm[dc.rows.values, gi["DDR1"]], index=dc.index), dc.gse_id)
            frac = zwithin(np.log((dc.fib + 1) / (dc["all"] - dc.mal + 1)), dc.gse_id)
            dd2 = dc.assign(col=col, ddr1z=xd, frac=frac)
            b, se = fit(dd2, xd * col, "cd8", extra=("col", "ddr1z", "frac"))
            # v4: 模型 SE 不可用(过离散), 交互项改用来源内置换 DDR1 的双侧 P
            pm = []
            for _ in range(cfg["B_perm"]):
                xp = xd.groupby(dc.gse_id).transform(lambda v: pd.Series(rng.permutation(v.values), index=v.index))
                pm.append(fit(dd2.assign(ddr1z=xp), xp * col, "cd8", extra=("col", "ddr1z", "frac"))[0])
            pm = np.array(pm)
            res.append(dict(analysis="secondary:DDR1xCOL1A1_interaction", outcome="cd8", n_samples=len(dc), n_sources=dc.gse_id.nunique(), beta=b, se=se, p_perm_two_sided=(1 + (np.abs(pm) >= abs(b)).sum()) / (1 + len(pm))))
pd.DataFrame(res).assign(note_se="model-based SE is not valid here (overdispersion); use permutation and gene-null P only").to_csv(OUT / "results.tsv", sep="\t", index=False); print(pd.DataFrame(res).round(4).to_string())
