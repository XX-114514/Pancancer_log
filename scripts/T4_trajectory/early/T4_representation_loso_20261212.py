"""Run in Project_v5/runs. Conditional within-source LOSO diagnostic."""
import json
from pathlib import Path
import numpy as np
import pandas as pd

base = Path("20261207_integration_v2_tumor_covarnet_v1/outputs/gavish2023/covarnet/tumor_units")
root = Path("20261209_integration_v2_tumor_covarnet_robustness_v1/outputs")
scores = root / "scores"
out = Path(__file__).resolve().parent
targets = ["CD8T_Tex_LAG3", "Str_CAF-inflam_CXCL8", "Endo_tip_ESM1"]


def frequency(folder):
    frame = pd.read_table(folder / "frequency.tsv", index_col=0).iloc[:, 1:].T
    frame.index = frame.index.str.removeprefix("unit:")
    assert frame.index.is_unique
    return frame


original = frequency(base)
positive = frequency(root / "variants/posfrac24").loc[original.index]
meta = pd.read_table(base / "unit_metadata.tsv", index_col=0)
meta.index = meta.index.astype(str).str.removeprefix("unit:")
meta = meta.loc[original.index]
assert original.shape == (901, 69) and meta.index.is_unique
np.testing.assert_allclose(original[targets], positive[targets])
programs = original.columns[44:68]
names = json.loads((scores / "scoring_summary.json").read_text())["programmes"]
cells = pd.read_table(scores / "cells_PRIVATE.tsv.gz", dtype=str, usecols=["source", "unit_id"])
raw = np.load(scores / "raw_scores_PRIVATE.npy", mmap_mode="r")
assert raw.shape == (len(cells), len(names))
columns = [names.index(p) for p in programs]
unit = original.index.get_indexer(cells.unit_id)
counts = np.bincount(unit[unit >= 0], minlength=len(original))
np.testing.assert_array_equal(counts, meta.malignant_cells)
means = np.zeros((len(original), 24))
pos = np.zeros_like(means)
winner = np.zeros((len(original), 25))
for rows in cells.groupby("source").indices.values():
    values = raw[rows][:, columns].astype(float)
    sd = np.nanstd(values, axis=0)
    z = np.nan_to_num((values - np.nanmean(values, axis=0)) / np.where(sd > 0, sd, np.nan))
    ids = unit[rows]
    valid = ids >= 0
    ids, z = ids[valid], z[valid]
    best = np.where(z.max(1) >= 1, z.argmax(1), 24)
    np.add.at(winner, (ids, best), 1)
    np.add.at(means, ids, z)
    np.add.at(pos, ids, z >= 1)
for array in (means, pos, winner):
    array /= counts[:, None]
for rebuilt, saved in [(winner, frequency(root / "variants/base24_srcz").loc[original.index, original.columns[44:]]), (pos, positive[programs])]:
    print("max frequency discrepancy", np.abs(rebuilt - saved.values).max(), flush=True)
    np.testing.assert_allclose(rebuilt, saved, atol=1e-7)


historical = original.iloc[:, 44:].values
print("historical reassignment equivalents", np.sum(abs(historical-winner)*counts[:,None])/2)
def predict(features, outcomes, groups):
    predictions = np.zeros_like(outcomes)
    for test in groups:
        train = np.setdiff1d(np.arange(len(features)), test)
        sd = features[train].std(0)
        scaled = features / np.where(sd > 0, sd, 1)
        design = scaled[train]
        penalty = len(train) * np.eye(design.shape[1])
        coefficients = np.linalg.solve(design.T @ design + penalty, design.T @ outcomes[train])
        predictions[test] = scaled[test] @ coefficients
    return predictions


summary, pairs, ablations = [], [], []
rng = np.random.default_rng(20261212)
for minimum in (50, 200):
    eligible = meta[meta.malignant_cells >= minimum]
    eligible = eligible[eligible.groupby("source").source.transform("size") >= 5]
    rows = original.index.get_indexer(eligible.index)
    groups = list(eligible.groupby("source").indices.values())

    def center(matrix):
        result = matrix[rows].copy()
        for ids in groups:
            result[ids] -= result[ids].mean(0)
        return result

    def sums(matrix):
        return np.array([matrix[ids].sum(0) for ids in groups])

    y = center(original[targets].values)
    denominator = sums(y**2)
    total = denominator.sum(0)
    weights = rng.multinomial(len(groups), np.full(len(groups), 1 / len(groups)), 10000)
    matrices = dict(exclusive=historical, rebuilt=winner, positive=pos, continuous=means, exclusive24=winner[:, :24])
    errors = {}
    for label, matrix in matrices.items():
        features = center(matrix)
        errors[label] = sums((y - predict(features, y, groups))**2)
        r2 = 1 - errors[label].sum(0) / total
        print(minimum, len(rows), len(groups), label, r2.round(5))
        for j, target in enumerate(targets):
            for k, program in enumerate(programs):
                rho = np.corrcoef(features[:, k], y[:, j])[0, 1]
                pairs.append([minimum, label, target, program, rho])
        for subset in ([17,18], [1,2,3,20], [6,12,13,14,15], [5,9]):
            keep = [k for k, name in enumerate(programs) if int(name[6:8]) not in subset]
            reduced = predict(features[:, keep], y, groups)
            loss = ((y - reduced)**2).sum(0) / total - (1 - r2)
            for j, target in enumerate(targets):
                ablations.append([minimum, label, target, str(subset), loss[j]])
    for label, reference in [("positive","exclusive"), ("continuous","exclusive"),
                             ("continuous","positive"), ("continuous","rebuilt"), ("positive","rebuilt"), ("positive","exclusive24"),
                             ("continuous","exclusive24")]:
        diff = errors[reference] - errors[label]
        delta = diff.sum(0) / total
        ci = np.quantile((weights @ diff) / (weights @ denominator), [.025,.975], axis=0)
        wins = (diff > 0).sum(0)
        print(label, reference, delta.round(4), ci.round(4).tolist(), wins)
        for j, target in enumerate(targets):
            summary.append([minimum,len(rows),len(groups),target,label,reference,
                            1-errors[label][:,j].sum()/total[j],1-errors[reference][:,j].sum()/total[j],
                            delta[j],ci[0,j],ci[1,j],wins[j]])
for name, data, header in [
    ("comparison", summary, "minimum units sources target model reference R2 reference_R2 delta low high wins"),
    ("correlations", pairs, "minimum model target program within_source_r"),
    ("ablation", ablations, "minimum model target removed delta_R2_full_minus_reduced")]:
    pd.DataFrame(data, columns=header.split()).to_csv(out / (name + ".tsv"), sep="\t", index=False)
