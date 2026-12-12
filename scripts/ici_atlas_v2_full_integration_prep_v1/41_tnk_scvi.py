"""Label-free scVI on all T/NK cells (HVG re-selected on T/NK; batch = library, libraries < --min-lib pooled per source).
usage: 41_tnk_scvi.py IN_H5AD OUT_DIR [--epochs 30] [--batch-size 2048] [--min-lib 50] [--max-cells 0]"""
import sys, json, argparse, time
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scvi, torch
p = argparse.ArgumentParser(); p.add_argument("inp"); p.add_argument("out"); p.add_argument("--epochs", type=int, default=30)
p.add_argument("--batch-size", type=int, default=2048); p.add_argument("--min-lib", type=int, default=50); p.add_argument("--seed", type=int, default=20261212)
a = p.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True); t0 = time.time()
scvi.settings.seed = a.seed; scvi.settings.num_threads = 8; acc = "gpu" if torch.cuda.is_available() else "cpu"
from lightning.pytorch.callbacks import Callback
class Tick(Callback):
    def on_train_epoch_end(self, trainer, pl_module):
        print("epoch", trainer.current_epoch + 1, {k: round(float(v), 2) for k, v in trainer.callback_metrics.items() if "elbo" in k}, round(time.time() - t0), "s", flush=True)
A = ad.read_h5ad(a.inp); A = A[:, A.var.hvg.to_numpy()].copy(); assert np.issubdtype(A.X.dtype, np.integer)
nz = np.asarray(A.X.sum(1)).ravel() > 0; print("cells with zero HVG counts dropped:", int((~nz).sum()), flush=True); A = A[nz].copy()
lk = A.obs.library_key.astype(str); n = lk.map(lk.value_counts()).astype(int).to_numpy()
A.obs["batch"] = np.where(n >= a.min_lib, lk, A.obs.source.astype(str) + "::small_libraries")
print("cells", A.n_obs, "genes", A.n_vars, "batches", A.obs.batch.nunique(), flush=True)
scvi.model.SCVI.setup_anndata(A, batch_key="batch")
m = scvi.model.SCVI(A, n_latent=30, n_layers=2, n_hidden=256, gene_likelihood="nb", dispersion="gene",
                    use_layer_norm="both", use_batch_norm="none", encode_covariates=True, dropout_rate=0.2)
m.train(max_epochs=a.epochs, batch_size=a.batch_size, accelerator=acc, devices=1, train_size=0.95, early_stopping=True, enable_progress_bar=False, callbacks=[Tick()])
np.save(out / "X_scVI_tnk.npy", m.get_latent_representation(batch_size=8192).astype(np.float32))
pd.Series(A.obs_names).to_csv(out / "cell_order_private.txt.gz", index=False, header=False)
m.save(str(out / "scvi_model"), overwrite=True, save_anndata=False)
h = m.history; el = {k: [round(float(x), 3) for x in h[k].iloc[:, 0].tolist()] for k in ("elbo_train", "elbo_validation") if k in h}
json.dump(dict(cells=int(A.n_obs), genes=int(A.n_vars), batches=int(A.obs.batch.nunique()), epochs_run=len(el.get("elbo_train", [])), elbo=el,
               scvi=scvi.__version__, accelerator=acc, labels_used="none", seconds=int(time.time() - t0)), open(out / "receipt.json", "w"), indent=1)
print("DONE", round(time.time() - t0), "s", flush=True)
