"""scVI integration then scANVI broad-lineage transfer, with whole-source label hold-out.
usage: 03_scvi_scanvi.py IN_H5AD OUT_DIR [--epochs 40] [--scanvi-epochs 20] [--holdout SRC1,SRC2] [--batch-size 1024] [--min-lib 50] [--umap-cells 200000]"""
import sys, json, argparse, time
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scvi, torch
p = argparse.ArgumentParser(); p.add_argument("inp"); p.add_argument("out"); p.add_argument("--epochs", type=int, default=40)
p.add_argument("--scanvi-epochs", type=int, default=20); p.add_argument("--holdout", default=""); p.add_argument("--batch-size", type=int, default=1024)
p.add_argument("--min-lib", type=int, default=50); p.add_argument("--umap-cells", type=int, default=200000); p.add_argument("--seed", type=int, default=20261209)
a = p.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True); t0 = time.time()
UNL = "Unlabelled"; scvi.settings.seed = a.seed; scvi.settings.num_threads = 8
A = ad.read_h5ad(a.inp); assert np.issubdtype(A.X.dtype, np.integer)
keep = np.asarray(A.X.sum(1)).ravel() > 0; A = A[keep].copy()
# technical batch = capture library; libraries below --min-lib cells are pooled per source
n = A.obs.library_key.map(A.obs.library_key.value_counts())
A.obs["batch"] = np.where(n >= a.min_lib, A.obs.library_key, A.obs.source.astype(str) + "::small_libraries")
hold = [s for s in a.holdout.split(",") if s]
A.obs["label_train"] = np.where(A.obs.source.isin(hold), UNL, A.obs.broad_lineage)
acc = "gpu" if torch.cuda.is_available() else "cpu"
from lightning.pytorch.callbacks import Callback
class Tick(Callback):
    def on_train_epoch_end(self, trainer, pl_module): print("epoch", trainer.current_epoch + 1, round(time.time() - t0), "s", flush=True)
scvi.model.SCVI.setup_anndata(A, batch_key="batch", labels_key="label_train")
m = scvi.model.SCVI(A, n_latent=30, n_layers=2, n_hidden=256, gene_likelihood="nb", dispersion="gene")
m.train(max_epochs=a.epochs, batch_size=a.batch_size, accelerator=acc, devices=1, train_size=0.9, early_stopping=True, enable_progress_bar=False, callbacks=[Tick()])
A.obsm["X_scVI"] = m.get_latent_representation(batch_size=8192); m.save(str(out/"scvi_model"), overwrite=True, save_anndata=False)
print("scVI done", round(time.time() - t0), "s", flush=True)
s = scvi.model.SCANVI.from_scvi_model(m, unlabeled_category=UNL, labels_key="label_train")
s.train(max_epochs=a.scanvi_epochs, n_samples_per_label=200, batch_size=a.batch_size, accelerator=acc, devices=1, enable_progress_bar=False, callbacks=[Tick()])
A.obsm["X_scANVI"] = s.get_latent_representation(batch_size=8192)
P = s.predict(soft=True, batch_size=8192); A.obs["pred_lineage"] = P.idxmax(1).to_numpy(); A.obs["pred_prob"] = P.max(1).to_numpy()
s.save(str(out/"scanvi_model"), overwrite=True, save_anndata=False)
print("scANVI done", round(time.time() - t0), "s", flush=True)
# evaluation: author-derived broad lineage vs prediction, per source; held-out sources never showed labels to the model
rows = []
for src, d in A.obs[A.obs.broad_lineage != UNL].groupby("source", observed=True):
    rec = d.groupby("broad_lineage", observed=True).apply(lambda g: (g.pred_lineage == g.broad_lineage).mean())
    rows.append(dict(source=src, held_out=src in hold, labelled_cells=len(d), labels=len(rec), accuracy=round(float((d.pred_lineage == d.broad_lineage).mean()), 4),
                     balanced_accuracy=round(float(rec.mean()), 4), worst_label=rec.idxmin(), worst_recall=round(float(rec.min()), 4)))
E = pd.DataFrame(rows); E.to_csv(out/"lineage_agreement_by_source.tsv", sep="\t", index=False); print(E.to_string(), flush=True)
pd.crosstab(A.obs.broad_lineage, A.obs.pred_lineage).to_csv(out/"lineage_confusion.tsv", sep="\t")
# batch mixing diagnostic on a subsample: fraction of 30 nearest neighbours from another source, per broad lineage
from sklearn.neighbors import NearestNeighbors
rng = np.random.default_rng(a.seed); ix = rng.choice(A.n_obs, min(A.n_obs, 100000), replace=False)
Z = A.obsm["X_scVI"][ix]; so = A.obs.source.to_numpy()[ix]; nn = NearestNeighbors(n_neighbors=31).fit(Z).kneighbors(Z, return_distance=False)[:, 1:]
other = (so[nn] != so[:, None]).mean(1)
mix = pd.DataFrame({"source": so, "other_source_neighbour_fraction": other, "lineage": A.obs.pred_lineage.to_numpy()[ix]})
mix.groupby("source").other_source_neighbour_fraction.mean().round(4).to_csv(out/"mixing_by_source.tsv", sep="\t")
mix.groupby("lineage").other_source_neighbour_fraction.mean().round(4).to_csv(out/"mixing_by_lineage.tsv", sep="\t")
A.obs[["source","shard","library_key","batch","broad_lineage","pred_lineage","pred_prob"]].to_csv(out/"cell_predictions_private.tsv.gz", sep="\t")
np.save(out/"X_scVI.npy", A.obsm["X_scVI"].astype(np.float32)); np.save(out/"X_scANVI.npy", A.obsm["X_scANVI"].astype(np.float32))
json.dump(dict(cells=int(A.n_obs), genes=int(A.n_vars), batches=int(A.obs.batch.nunique()), sources=int(A.obs.source.nunique()), holdout=hold, accelerator=acc,
               scvi_epochs_run=len(m.history["elbo_train"]), scvi=scvi.__version__, low_confidence_fraction=round(float((A.obs.pred_prob < 0.8).mean()), 4),
               mean_other_source_neighbour_fraction=round(float(other.mean()), 4), seconds=round(time.time() - t0)), open(out/"receipt.json", "w"), indent=1)
print(open(out/"receipt.json").read())
