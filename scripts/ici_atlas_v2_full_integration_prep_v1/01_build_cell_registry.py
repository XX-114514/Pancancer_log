"""Harmonised per-cell registry (private) and source-level summary for all pointers in the ICI atlas v2 registry.
usage: 01_build_cell_registry.py DEDUP_RUN OUT_RUN"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd, zarr
from anndata.io import read_elem
sys.path.insert(0, str(Path(__file__).parent))
from ici_reader import Reader, LEGACY_FLAGS
import harmonize as H

dedup, out = Path(sys.argv[1]), Path(sys.argv[2])
(out/"obs_private").mkdir(exist_ok=True); (out/"tables").mkdir(exist_ok=True)
R = Reader(dedup); summ = []; vocab = []
def key(df, cols): return df[cols].astype(str).agg("|".join, axis=1)
for r in R.registry[R.registry.version.eq("v2_new")].itertuples():
    cfg = H.SHARDS[r.shard]
    obs = read_elem(zarr.open_group(r.count_pointer, mode="r")["obs"])
    q = pd.read_csv(dedup/"obs_private"/f"{r.shard}_active_qc_private.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    assert len(q) == len(obs) == r.cells
    d = pd.DataFrame({"cell_uid": q.cell_uid.to_numpy(), "source": r.cohort, "shard": r.shard})
    obs = obs.reset_index(drop=True)
    d["library_key"] = r.cohort + "::" + key(obs, cfg["library"])
    d["patient_key"] = (r.cohort + "::" + obs[cfg["patient"]].astype(str)) if cfg["patient"] else ""
    for f in ("timepoint","tissue","response"):
        d[f] = obs[cfg[f]].astype(str).to_numpy() if cfg[f] else ""
    d["author_major"] = obs[cfg["major"]].astype(str).to_numpy() if cfg["major"] else ""
    d["author_fine"] = obs[cfg["fine"]].astype(str).to_numpy() if cfg["fine"] else ""
    d["broad_lineage"] = H.broad_series(r.shard, obs).to_numpy()
    d["capture_scope"] = cfg["capture"]; d["composition_tier"] = cfg["composition"]
    for f in ("active_after_dedup","preliminary_screen_pass","qc_ready"):
        d[f] = q[f].str.lower().eq("true").to_numpy()
    d.to_csv(out/"obs_private"/f"{r.shard}_registry_private.tsv.gz", sep="\t", index=False)
    lab = d["author_major"].where(d["author_major"].ne(""), d["author_fine"])
    for (a, b), n in d.assign(lab=lab).groupby(["lab","broad_lineage"]).size().items():
        vocab.append(dict(shard=r.shard, author_label=a, broad_lineage=b, cells=int(n)))
    summ.append(dict(source=r.cohort, shard=r.shard, cells=len(d), active=int(d.active_after_dedup.sum()), first_pass=int(d.preliminary_screen_pass.sum()),
                     qc_ready=int(d.qc_ready.sum()), libraries=int(d.library_key.nunique()), patients=int(d.patient_key.nunique()) if cfg["patient"] else -1,
                     labelled_fraction=round(float((d.broad_lineage != H.UNLABELLED).mean()), 4), capture_scope=cfg["capture"], composition_tier=cfg["composition"],
                     **{f"n_{b}": int((d.broad_lineage == b).sum()) for b in H.BROAD}))
    print(r.shard, len(d), flush=True)
# legacy authority object
z = zarr.open_group(R.legacy_rows.count_pointer.iloc[0], mode="r"); o = z["obs"]
col = lambda c: np.asarray(read_elem(o[c])).astype(str)
L = pd.DataFrame({"cell_uid": col(o.attrs["_index"]), "source": col("dataset"), "library": col("library_id"), "patient": col("patient_id"),
                  "timepoint": col("timepoint"), "tissue": col("tissue"), "response": col("source_response"),
                  "author_major": col("major"), "author_fine": col("subcluster"), "capture_scope": col("capture_scope")})
ready = np.ones(len(L), dtype=bool)
for f in LEGACY_FLAGS: ready &= ~pd.Series(col(f)).str.strip().str.lower().isin(["true","1","yes"]).to_numpy()
L["qc_ready"] = ready
L = L[L.source.isin(R.legacy_rows.cohort)].copy()
L["shard"] = "legacy_authority"; L["library_key"] = L.source + "::" + L.library; L["patient_key"] = L.source + "::" + L.patient
L["broad_lineage"] = L.author_major.map(H.LEGACY_MAJOR).fillna(H.UNLABELLED)
L["composition_tier"] = np.where(L.capture_scope.str.startswith("whole_tumor"), "composition_valid", "state_valid")
L["active_after_dedup"] = True; L["preliminary_screen_pass"] = True
keep = ["cell_uid","source","shard","library_key","patient_key","timepoint","tissue","response","author_major","author_fine","broad_lineage","capture_scope","composition_tier","active_after_dedup","preliminary_screen_pass","qc_ready"]
L[keep].to_csv(out/"obs_private"/"legacy_authority_registry_private.tsv.gz", sep="\t", index=False)
for s, d in L.groupby("source"):
    summ.append(dict(source=s, shard="legacy_authority", cells=len(d), active=len(d), first_pass=len(d), qc_ready=int(d.qc_ready.sum()), libraries=int(d.library_key.nunique()),
                     patients=int(d.patient_key.nunique()), labelled_fraction=round(float((d.broad_lineage != H.UNLABELLED).mean()), 4),
                     capture_scope="|".join(sorted(d.capture_scope.unique())), composition_tier="|".join(sorted(d.composition_tier.unique())),
                     **{f"n_{b}": int((d.broad_lineage == b).sum()) for b in H.BROAD}))
S = pd.DataFrame(summ); S.to_csv(out/"tables"/"source_shard_summary.tsv", sep="\t", index=False)
pd.DataFrame(vocab).to_csv(out/"tables"/"author_label_to_broad_lineage.tsv", sep="\t", index=False)
print(S[["source","shard","cells","first_pass","qc_ready","libraries","patients","labelled_fraction"]].to_string())
print("TOTAL", S.cells.sum(), S.first_pass.sum(), S.qc_ready.sum())
