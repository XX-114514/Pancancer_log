"""T/NK fine-label stability: the two checks the annotation plan left open.
(1) Resolution: do the r3-based fine labels survive at r1 / r2? Each coarser cluster takes the majority fine label of its
    cells; that label is pushed back to every cell and compared with the cell's actual fine label (agreement, per-label
    recall, how many labels die out), plus ARI between the partitions.
(2) Embedding: same majority-transfer test against clusters computed on a second (converged) scVI latent, if given.
Descriptive only; no p values. usage: 45_tnk_stability.py CLUSTER_DIR LABEL_DIR OUT_DIR [--alt-clusters DIR] [--key leiden_r3]"""
import json, argparse, time
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import adjusted_rand_score as ARI, adjusted_mutual_info_score as AMI
p = argparse.ArgumentParser(); p.add_argument("clusters"); p.add_argument("labels"); p.add_argument("out")
p.add_argument("--alt-clusters", default=""); p.add_argument("--key", default="leiden_r3")
a = p.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True); t0 = time.time()
say = lambda *m: print(*m, round(time.time() - t0), "s", flush=True)

C = pd.read_csv(Path(a.clusters) / "cell_tnk_clusters_private.tsv.gz", sep="\t", index_col=0, low_memory=False)
F = pd.read_csv(Path(a.labels) / "cell_tnk_fine_private.tsv.gz", sep="\t", index_col=0, low_memory=False)
F = F.reindex(C.index); assert F.fine_label.notna().all(), "label file does not cover the cluster file"
lab = F.fine_label.astype(str).to_numpy(); conf = F.confidence.astype(str).to_numpy()
keys = [c for c in C.columns if c.startswith("leiden_r") and not c.endswith("_vote")]
say("cells", len(C), "cluster keys", keys)

def transfer(cl, name):
    """Majority fine label per cluster of `cl`, pushed back to cells; compare with the real fine label."""
    d = pd.DataFrame({"cl": np.asarray(cl), "lab": lab})
    maj = d.groupby("cl").lab.agg(lambda s: s.value_counts().idxmax())
    got = maj.reindex(d.cl).to_numpy()
    rows = []
    for L in pd.unique(lab):
        m = lab == L
        rows.append(dict(fine_label=L, cells=int(m.sum()), recall=round(float((got[m] == L).mean()), 4),
                         survives_as_majority=bool((maj == L).any()), n_clusters_majority=int((maj == L).sum()),
                         recall_high_conf=round(float((got[m & (conf == "high")] == L).mean()), 4) if (m & (conf == "high")).any() else np.nan))
    per = pd.DataFrame(rows).sort_values("cells", ascending=False)
    return dict(comparison=name, clusters=int(pd.Series(cl).nunique()), labels_recovered=int(maj.nunique()),
                labels_lost=int(len(pd.unique(lab)) - maj.nunique()), cell_agreement=round(float((got == lab).mean()), 4),
                cell_agreement_high_conf=round(float((got[conf == "high"] == lab[conf == "high"]).mean()), 4),
                ari_vs_reference_partition=round(float(ARI(C[a.key].to_numpy(), np.asarray(cl))), 4),
                ami_vs_reference_partition=round(float(AMI(C[a.key].to_numpy(), np.asarray(cl))), 4)), per

summ, pers = [], []
for k in keys:
    s, per = transfer(C[k].to_numpy(), k); s["source"] = "same_latent"; summ.append(s); pers.append(per.assign(comparison=k)); say(k, s["cell_agreement"])
if a.alt_clusters:
    A = pd.read_csv(Path(a.alt_clusters) / "cell_tnk_clusters_private.tsv.gz", sep="\t", index_col=0, low_memory=False)
    A = A.reindex(C.index)
    for k in [c for c in A.columns if c.startswith("leiden_r") and not c.endswith("_vote")]:
        if A[k].isna().any(): say("skip", k, "alt latent does not cover all cells"); continue
        s, per = transfer(A[k].to_numpy(), "alt_" + k); s["source"] = "converged_latent"; summ.append(s)
        pers.append(per.assign(comparison="alt_" + k)); say("alt", k, s["cell_agreement"])

S = pd.DataFrame(summ)[["comparison", "source", "clusters", "labels_recovered", "labels_lost", "cell_agreement",
                        "cell_agreement_high_conf", "ari_vs_reference_partition", "ami_vs_reference_partition"]]
S.to_csv(out / "label_stability_summary.tsv", sep="\t", index=False)
pd.concat(pers).to_csv(out / "label_stability_by_label.tsv", sep="\t", index=False)
print(S.to_string(index=False), flush=True)
json.dump(dict(cells=int(len(C)), reference_key=a.key, keys=keys, alt_clusters=bool(a.alt_clusters),
               labels=int(len(pd.unique(lab))), seconds=int(time.time() - t0)), open(out / "receipt.json", "w"), indent=1)
say("DONE")
