#!/usr/bin/env python
"""Source-balanced refit, step 1 (pre-registered 2026-12-14): build the scaled matrix once and draw balanced unit sets.

The node min-max scaling of the author code ((z - rowmin)/rowmax) is computed on ALL units and frozen, so a draw
changes only which columns take part in the fit, not how the nodes are scaled. Sources above the cap are subsampled
without replacement; sources below it are kept whole.
usage: 26_balanced_draws.py FREQUENCY_TSV UNIT_METADATA OUT_DIR [--cap 45] [--draws 50] [--seed 20261214]"""
import argparse, json
from pathlib import Path
import numpy as np, pandas as pd

p = argparse.ArgumentParser()
p.add_argument("frequency"); p.add_argument("meta"); p.add_argument("out")
p.add_argument("--cap", type=int, default=45); p.add_argument("--draws", type=int, default=50)
p.add_argument("--seed", type=int, default=20261214)
a = p.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

F = pd.read_csv(a.frequency, sep="\t", index_col=0)
F = F.drop(columns=[c for c in ("majorCluster",) if c in F.columns])       # nodes x units
F.columns = F.columns.str.replace("^unit:", "", regex=True)                # as the test scripts do
z = F.to_numpy(dtype=float)
x = z - z.min(1, keepdims=True)
x = x / x.max(1, keepdims=True)
assert np.isfinite(x).all() and (x >= 0).all() and (x <= 1).all()
X = pd.DataFrame(x, index=F.index, columns=F.columns)
empty = X.columns[X.sum(0) == 0]
X = X.drop(columns=empty)                                                  # all-zero units are dropped by the fit
X.to_csv(out / "scaled_all_units.tsv", sep="\t")

U = pd.read_csv(a.meta, sep="\t", index_col=0, dtype=str, keep_default_na=False)
U = U.loc[U.index.isin(X.columns)]
counts = U.source.value_counts().to_dict()
rng = np.random.default_rng(a.seed)
rows = []
for d in range(1, a.draws + 1):
    sel = []
    for s, idx in U.groupby("source").groups.items():
        idx = np.asarray(sorted(idx))
        sel.extend(idx if len(idx) <= a.cap else rng.choice(idx, a.cap, replace=False))
    sel = sorted(set(sel))
    (out / f"units_draw{d:03d}.txt").write_text("\n".join(sel) + "\n")
    rows.append({"draw": d, "units": len(sel), **U.loc[sel].source.value_counts().to_dict()})
pd.DataFrame(rows).to_csv(out / "draw_units.tsv", sep="\t", index=False)
json.dump({"frequency": a.frequency, "meta": a.meta, "cap": a.cap, "draws": a.draws, "seed": a.seed,
           "nodes": int(X.shape[0]), "units_total": int(X.shape[1]), "units_dropped_all_zero": list(empty),
           "units_per_source": counts},
          open(out / "receipt.json", "w"), indent=1, sort_keys=True)
print("nodes", X.shape[0], "units", X.shape[1], "dropped", len(empty))
print(pd.DataFrame(rows).head())
