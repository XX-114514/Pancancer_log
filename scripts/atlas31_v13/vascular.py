#!/usr/bin/env python3
"""Vascular composition checks for atlas31 v13; prints aggregates only."""

from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np
import pandas as pd


def read_tsv(path):
    return pd.read_csv(path, sep="\t", index_col=0)


def corr(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    return cross_r(
        np.array([[np.sum(a * a), np.sum(a * b)], [np.sum(a * b), np.sum(b * b)]]), 0, 1
    )


def centered_frame(frame, cols):
    z = frame.copy()
    for col in cols:
        z[col] = frame[col] - frame.groupby(["source", "oncotree"])[col].transform(
            "mean"
        )
    return z


def source_crossproducts(frame, columns):
    """Return source-level crossproducts after source×cancer centering."""
    centered = centered_frame(frame, columns)
    sources = centered.source.dropna().unique()
    mats = []
    for src in sources:
        x = centered.loc[centered.source.eq(src), columns].to_numpy(float)
        mats.append(x.T @ x)
    return sources, np.asarray(mats)


def bootstrap_weights(n_boot, n_sources, seed):
    rng = np.random.default_rng(seed)
    # Each replicate draws the observed number of sources with replacement.
    return rng.multinomial(n_sources, np.full(n_sources, 1 / n_sources), size=n_boot)


def cross_r(cross, i, j, covars=()):
    if covars:
        cc = cross[np.ix_(covars, covars)]
        xy = (
            cross[i, j]
            - cross[i, list(covars)] @ np.linalg.pinv(cc) @ cross[list(covars), j]
        )
        xx = (
            cross[i, i]
            - cross[i, list(covars)] @ np.linalg.pinv(cc) @ cross[list(covars), i]
        )
        yy = (
            cross[j, j]
            - cross[j, list(covars)] @ np.linalg.pinv(cc) @ cross[list(covars), j]
        )
    else:
        xx, yy, xy = cross[i, i], cross[j, j], cross[i, j]
    return float(xy / np.sqrt(xx * yy)) if xx > 0 and yy > 0 else np.nan


def bootstrap_ci(mats, weights, stat):
    totals = np.einsum("bs,sij->bij", weights, mats, optimize=True)
    vals = np.asarray([stat(c) for c in totals], float)
    vals = vals[np.isfinite(vals)]
    return tuple(np.quantile(vals, [0.025, 0.975])) if len(vals) else (np.nan, np.nan)


def analyze(paired, bootstrap=3000, seed=31):
    base = paired / "frequency.tsv"
    meta = read_tsv(Path("compose/unit_meta.tsv"))
    # frequency is node × (group, units); group is descriptive metadata.
    f = read_tsv(base).iloc[:, 1:].T
    meta = meta.loc[meta.index.intersection(f.index)]
    f = f.loc[meta.index]
    required = {"source", "oncotree", "patient", "EC", "FibMural", "CD4T", "CD8T"}
    if not required.issubset(meta.columns):
        raise ValueError(f"unit_meta missing {sorted(required - set(meta.columns))}")

    def freq(node):
        if node not in f:
            raise ValueError(f"missing node {node}")
        return f[node]

    def count(node, lineage):
        return freq(node) * meta[lineage]

    for depth in (20, 50, 100):
        ok = (meta.EC >= depth) & (meta.FibMural >= depth)
        m = meta.loc[ok]
        q = m[["source", "oncotree", "patient"]].copy()
        q["ec4_count"] = count("EC:4", "EC").loc[ok]
        q["ec10_count"] = count("EC:10", "EC").loc[ok]
        q["pc_count"] = count("FibMural:12", "FibMural").loc[ok]
        q["fm4_count"] = count("FibMural:4", "FibMural").loc[ok]
        q["caf_count"] = sum(count(f"FibMural:{k}", "FibMural") for k in (0, 1, 3)).loc[
            ok
        ]
        q["log_ec"] = np.log((q.ec4_count + 0.5) / (q.ec10_count + 0.5))
        q["log_pc"] = np.log((q.pc_count + 0.5) / (q.caf_count + 0.5))
        q["log_pc_fm4"] = np.log((q.pc_count + q.fm4_count + 0.5) / (q.caf_count + 0.5))
        q["log_ec_depth"] = np.log(m.EC)
        q["log_fm_depth"] = np.log(m.FibMural)
        # Paired associations use within-lineage frequencies, averaged per patient.
        q["ec4_freq"] = freq("EC:4").loc[ok]
        q["ec10_freq"] = freq("EC:10").loc[ok]
        q["pc_freq"] = freq("FibMural:12").loc[ok]
        columns = [
            "log_ec",
            "log_pc",
            "log_pc_fm4",
            "log_ec_depth",
            "log_fm_depth",
            "ec4_freq",
            "ec10_freq",
            "pc_freq",
        ]
        patients = (
            q.groupby(["source", "oncotree", "patient"])[columns].mean().reset_index()
        )
        cols = columns
        sources, mats = source_crossproducts(patients, cols)
        weights = bootstrap_weights(bootstrap, len(sources), seed + depth)
        ix = {c: i for i, c in enumerate(cols)}
        adj = lambda c: cross_r(
            c, ix["log_ec"], ix["log_pc"], [ix["log_ec_depth"], ix["log_fm_depth"]]
        )
        primary = adj(np.sum(mats, axis=0))
        lo, hi = bootstrap_ci(mats, weights, adj)
        loo = []
        for src in sources:
            keep = sources != src
            loo.append(adj(np.sum(mats[keep], axis=0)))

        # Frequency correlations and EC4−EC10 difference use the same source draws.
        def fr(which, cross):
            return cross_r(cross, ix[which], ix["pc_freq"])

        pair_results = {}
        for label, col in [("EC4", "ec4_freq"), ("EC10", "ec10_freq")]:
            pair_results[label] = fr(col, np.sum(mats, axis=0))
            cil = bootstrap_ci(mats, weights, lambda x, c=col: fr(c, x))
            print(
                "vascular_pair",
                depth,
                label,
                len(patients),
                f"r={pair_results[label]:.4f}",
                f"ci95={cil[0]:.4f},{cil[1]:.4f}",
            )
        diff = pair_results["EC4"] - pair_results["EC10"]
        dlo, dhi = bootstrap_ci(
            mats, weights, lambda x: fr("ec4_freq", x) - fr("ec10_freq", x)
        )
        # Compute true EC4+EC10 merged frequency against pericyte frequency.
        q2 = patients.copy()
        q2["ecmerged"] = q2.ec4_freq + q2.ec10_freq
        c2s, c2m = source_crossproducts(q2, ["ecmerged", "pc_freq"])
        mr = cross_r(np.sum(c2m, axis=0), 0, 1)
        mlo, mhi = bootstrap_ci(c2m, weights, lambda x: cross_r(x, 0, 1))
        print(
            "vascular_pair",
            depth,
            "EC4plus10",
            len(patients),
            f"r={mr:.4f}",
            f"ci95={mlo:.4f},{mhi:.4f}",
        )
        print(
            "vascular_pair_difference",
            depth,
            f"EC4_minus_EC10={diff:.4f}",
            f"ci95={dlo:.4f},{dhi:.4f}",
        )
        # FM4 sensitivity uses same primary crossproduct matrix and bootstrap draws.
        sens = lambda c: cross_r(
            c, ix["log_ec"], ix["log_pc_fm4"], [ix["log_ec_depth"], ix["log_fm_depth"]]
        )
        sl, sh = bootstrap_ci(mats, weights, sens)
        raw = cross_r(np.sum(mats, axis=0), ix["log_ec"], ix["log_pc"])
        print(
            "vascular_primary",
            depth,
            len(patients),
            f"raw={raw:.4f}",
            f"adjusted={primary:.4f}",
            f"ci95={lo:.4f},{hi:.4f}",
            f"loo={np.nanmin(loo):.4f},{np.nanmax(loo):.4f}",
            f"fm4={sens(np.sum(mats, axis=0)):.4f}",
            f"fm4_ci95={sl:.4f},{sh:.4f}",
        )
    # Immune controls use frequency and require both lineage depths >=20.
    ok = (meta.CD4T >= 20) & (meta.CD8T >= 20)
    mm = meta.loc[ok]
    immune = []
    for label, clusters in [
        ("old", (3, 9, 10, 17)),
        ("new", (8, 9, 10, 17)),
        ("only9", (9,)),
    ]:
        tex = sum(freq(f"CD8T:{k}") for k in clusters).loc[ok]
        for target, nodes in [
            ("CD4T3", ["CD4T:3"]),
            ("Treg", ["CD4T:7", "CD4T:10", "CD4T:11"]),
        ]:
            tar = sum(freq(n) for n in nodes).loc[ok]
            z = pd.DataFrame(
                {
                    "source": mm.source,
                    "oncotree": mm.oncotree,
                    "patient": mm.patient,
                    "tex": tex,
                    "target": tar,
                }
            )
            p = (
                z.groupby(["source", "oncotree", "patient"])[["tex", "target"]]
                .mean()
                .reset_index()
            )
            src, mat = source_crossproducts(p, ["tex", "target"])
            ww = bootstrap_weights(bootstrap, len(src), seed + 200)
            rr = cross_r(np.sum(mat, axis=0), 0, 1)
            lo, hi = bootstrap_ci(mat, ww, lambda c: cross_r(c, 0, 1))
            immune.append((label, target, len(p), rr, lo, hi))
    for label, target, n, rr, lo, hi in immune:
        print(
            "immune_control", label, target, n, f"r={rr:.4f}", f"ci95={lo:.4f},{hi:.4f}"
        )
    return immune


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paired", type=Path, required=True)
    args = ap.parse_args()
    analyze(args.paired)


if __name__ == "__main__":
    main()
