"""Match abundance modules across four inputs and compare with HGNC factors."""
from pathlib import Path
import sys
import warnings
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from sklearn.decomposition import NMF
from sklearn.exceptions import ConvergenceWarning
from sklearn.metrics import adjusted_rand_score


def read(path):
    return pd.read_table(path, index_col=0)


def alternate(path):
    z = read(path/"frequency.tsv").iloc[:, 1:].T
    z = (z - z.min()) / (z.max() - z.min())
    z = z.loc[z.sum(axis=1) > 0]
    best = np.inf
    for seed in range(20261225, 20261255):
        model = NMF(5, init="random", random_state=seed, max_iter=2000, tol=1e-5)
        with warnings.catch_warnings():
            warnings.simplefilter("error", ConvergenceWarning)
            try:
                w = model.fit_transform(z.values)
            except ConvergenceWarning:
                continue
        if model.reconstruction_err_ < best:
            best = model.reconstruction_err_
            activity = w * model.components_.sum(axis=1)
    if not np.isfinite(best):
        raise ValueError("no converged start")
    return pd.DataFrame(activity / activity.sum(axis=1, keepdims=True), index=z.index,
                        columns=[f"N{i+1}" for i in range(5)])


def match(ref, other):
    if not ref.index.equals(other.index) or ref.shape != other.shape:
        raise ValueError("inconsistent inputs")
    r = np.corrcoef(ref.T, other.T)[:ref.shape[1], ref.shape[1]:]
    return other.iloc[:, linear_sum_assignment(-r)[1]]


def main(p, v, d):
    paths = dict(raw=p, subtype=v/"sub", state=d/"state", ab=d/"ab")
    fits = {k: read(path/"assemble/sample_CM_activity.tsv") for k,path in paths.items()}
    ix = fits["ab"].index
    assert len(ix) == 1083 and ix.is_unique
    src = read("compose/unit_meta.tsv").loc[ix,"source"]
    assert src.notna().all()

    def center(x):
        return x - x.groupby(src).transform("mean")

    def summarize(fits):
        rows, acts = [], {}
        ref = fits["raw"].loc[ix]
        for key, x in fits.items():
            assert len(x) == (1083 if key.endswith("ab") else 1085)
            y = match(ref, x.loc[ix])
            a, b = ref.values.argmax(1), y.values.argmax(1)
            for i, col in enumerate(ref):
                left, right = center(ref[col]), center(y.iloc[:,i])
                loo = [left[src != g].corr(right[src != g]) for g in src.unique()]
                rows.append([key,col,y.columns[i],ref[col].corr(y.iloc[:,i]),
                             left.corr(right),min(loo),max(loo),(a==b).mean(),adjusted_rand_score(a,b)])
            y.columns = ref.columns
            acts[key] = center(y)
        pd.DataFrame(rows,columns="fit module matched r within loo_min loo_max agreement ARI".split()).to_csv(
            d/"retention.tsv", sep="\t", index=False, float_format="%.6f")
        return acts

    if not (d/"alternate_raw.tsv").exists():
        for k, path in reversed(list(paths.items())):
            alternate(path).to_csv(d/f"alternate_{k}.tsv", sep="\t")
    fits.update({"alt_"+k: read(d/f"alternate_{k}.tsv") for k in paths})
    acts = summarize(fits)
    if (d/"fit/complete.json").exists():
        factors = center(read(d/"fit/factors.tsv").loc[ix])
        rows = []
        for col in acts["raw"]:
            for factor in factors:
                rows.append([col,factor]+[x[col].corr(factors[factor]) for x in acts.values()])
        pd.DataFrame(rows, columns=["module","factor",*acts]).to_csv(
            d/"links.tsv", sep="\t", index=False, float_format="%.6f")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
