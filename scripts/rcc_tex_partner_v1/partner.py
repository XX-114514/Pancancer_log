"""RCC paired marker contrast. Operate in a new private directory."""

from itertools import product
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "rcc_tex_cxcl9_depth_v1"))
from analyze import run
from compute import TEX, load


def exact(d):
    signs = np.array(list(product([-1, 1], repeat=len(d))))
    return np.mean(signs @ d >= d.sum() - 1e-12)


def summarize(logs, patient):
    # Subtract within each section BEFORE taking patient medians.
    diff = logs[:, :100] - logs[:, 100:]
    units = np.unique(patient)

    def collapse(z):
        return np.stack([np.median(z[patient == p], axis=0) for p in units])

    return collapse(diff), collapse(logs[:, [0, 100]]).mean(axis=0)


def main():
    genes = np.load("genes.npy").tolist()
    targets = [genes.index(g) for g in ("CXCL9", "LAMP3")]
    kept = []
    totals = np.zeros(len(genes))
    size = 0
    files = sorted(Path(".").glob("section*.npz"))
    assert len(files) == 38
    for f in files:
        i = int(f.stem[7:])
        y = sparse.load_npz(f"my{i}.npz")
        if not 30 <= y[:, targets[1]].nnz < y.shape[0]:
            continue
        pid, x, y, a, b = load(i, 131)
        pos = b[:, targets].sum(axis=0).A1
        if min(len(x), len(y)) < 30 or min(a.sum(), *pos) < 5 or max(pos) >= len(y):
            continue
        kept.append((i, pid))
        totals += b.sum(axis=0).A1
        size += len(y)
    patient = np.array([p for _, p in kept])
    print("sections and patients", len(kept), len(np.unique(patient)), flush=True)
    if len(np.unique(patient)) < 5:
        raise SystemExit("insufficient patients")
    rates = totals / size
    skip = set(TEX + ["CXCL9", "CXCL10", "CXCL11", "LAMP3"])
    columns = []
    for t in targets:
        controls = [
            j
            for j in np.argsort(abs(rates - rates[t]), kind="stable")
            if genes[j] not in skip and rates[j] > 0
        ][:99]
        assert len(controls) == 99
        skip.update(genes[j] for j in controls)
        columns.extend([t] + controls)
        print(genes[t], rates[t], rates[controls].min(), rates[controls].max())
    assert len(set(columns)) == 200
    logs = []
    for i, pid in kept:
        _, x, y, a, b = load(i, 131)
        draws = (
            run(x, y, a, b[:, columns].toarray(), "tile", 20261228 + i)[:200] * a.sum()
        )
        assert np.isfinite(draws).all() and draws.min() >= 0
        logs.append(np.log2((draws[0] + 0.5) / (draws[1:].mean(0) + 0.5)))
    diff, sides = summarize(np.stack(logs), patient)
    d = diff[:, 0]
    delta = diff.mean(axis=0)
    p = exact(d)
    gene_p = (1 + np.sum(delta[1:] >= delta[0] - 1e-12)) / 100
    loo = (d.sum() - d) / (len(d) - 1)
    pd.DataFrame(
        dict(
            cx_gene=np.array(genes)[columns[:100]],
            cx_rate=rates[columns[:100]],
            lamp_gene=np.array(genes)[columns[100:]],
            lamp_rate=rates[columns[100:]],
            mean_delta=delta,
        )
    ).to_csv("pairs.tsv", sep="\t", index=False)
    result = dict(
        sections=len(kept),
        patients=len(d),
        positive=sum(d > 0),
        cx=sides[0],
        lamp=sides[1],
        delta=delta[0],
        perm_p=p,
        gene_p=gene_p,
        loo_min=loo.min(),
        loo_max=loo.max(),
        support=delta[0] > 0 and np.mean(d > 0) >= 0.6 and p < 0.05 and gene_p < 0.05,
    )
    pd.DataFrame([result]).to_csv("summary.tsv", sep="\t", index=False)
    print(result)


if __name__ == "__main__":
    assert exact(np.ones(5)) == 1 / 32 and exact(np.zeros(5)) == 1
    toy = np.zeros((4, 200))
    toy[:, 0] = [0, 3, 10, 1]
    toy[:, 100] = [2, 0, 9, 1]
    paired, _ = summarize(toy, np.array([0, 0, 0, 1]))
    assert np.array_equal(paired[:, 0], [1, 0])
    main()
