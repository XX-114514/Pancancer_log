"""Label-free latent for every admitted cell: reuse the backbone scVI model of step 07 (trained without labels) and map
all non-backbone cells with scArches surgery on the scVI model itself, so no author label touches the latent space.
usage: 30_scvi_map_all.py IN_H5AD MAP_DIR OUT_DIR [--query-epochs 10] [--batch-size 2048] [--min-lib 50]"""
import sys, json, argparse, time
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scvi, torch
p = argparse.ArgumentParser(); p.add_argument("inp"); p.add_argument("mapdir"); p.add_argument("out")
p.add_argument("--query-epochs", type=int, default=10); p.add_argument("--batch-size", type=int, default=2048); p.add_argument("--min-lib", type=int, default=50)
p.add_argument("--seed", type=int, default=20261211)
a = p.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True); t0 = time.time()
scvi.settings.seed = a.seed; scvi.settings.num_threads = 8; acc = "gpu" if torch.cuda.is_available() else "cpu"; UNL = "Unlabelled"
A = ad.read_h5ad(a.inp); A = A[:, A.var.hvg.to_numpy()].copy(); A = A[np.asarray(A.X.sum(1)).ravel() > 0].copy()
lk = A.obs.library_key.astype(str); n = lk.map(lk.value_counts()).astype(int).to_numpy()
A.obs["batch"] = np.where(n >= a.min_lib, lk, A.obs.source.astype(str) + "::small_libraries")
isb = (A.obs.scope == "backbone").to_numpy()
A.obs["label_train"] = np.where(isb, A.obs.broad_lineage.astype(str), UNL)   # same setup fields as step 07; scVI itself ignores labels
B = A[isb].copy(); Q = A[~isb].copy(); del A
m = scvi.model.SCVI.load(str(Path(a.mapdir) / "scvi_model"), adata=B)
Zb = m.get_latent_representation(batch_size=8192).astype(np.float32); print("backbone latent", Zb.shape, round(time.time() - t0), "s", flush=True)
q = scvi.model.SCVI.load_query_data(Q, m, freeze_dropout=True)
q.train(max_epochs=a.query_epochs, batch_size=a.batch_size, accelerator=acc, devices=1, plan_kwargs=dict(weight_decay=0.0), enable_progress_bar=False)
Zq = q.get_latent_representation(batch_size=8192).astype(np.float32); q.save(str(out / "scvi_query_model"), overwrite=True, save_anndata=False)
np.save(out / "X_scVI_all.npy", np.vstack([Zb, Zq]))
pd.Series(np.concatenate([B.obs_names.to_numpy(), Q.obs_names.to_numpy()])).to_csv(out / "cell_order_private.txt.gz", index=False, header=False)
json.dump(dict(backbone=int(B.n_obs), query=int(Q.n_obs), latent=int(Zb.shape[1]), query_epochs=a.query_epochs, scvi=scvi.__version__, accelerator=acc,
               labels_used="none (scVI only)", seconds=round(time.time() - t0)), open(out / "receipt.json", "w"), indent=1)
print(open(out / "receipt.json").read())
