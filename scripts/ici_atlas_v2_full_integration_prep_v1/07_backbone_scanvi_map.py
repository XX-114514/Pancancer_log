"""Backbone-then-map integration (Salcher 2022 pattern): scVI -> scANVI on the non-enriched tumour backbone,
then scArches surgery maps sorted / enriched tumour libraries and non-tumour tissues onto it.
Query cells never show their author labels to the model, so query agreement is an out-of-source estimate.
usage: 07_backbone_scanvi_map.py IN_H5AD OUT_DIR [--epochs 30] [--scanvi-epochs 15] [--query-epochs 10] [--batch-size 2048] [--min-lib 50]"""
import sys, json, argparse, time
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scvi, torch
p = argparse.ArgumentParser(); p.add_argument("inp"); p.add_argument("out"); p.add_argument("--epochs", type=int, default=30)
p.add_argument("--scanvi-epochs", type=int, default=15); p.add_argument("--query-epochs", type=int, default=10); p.add_argument("--batch-size", type=int, default=2048)
p.add_argument("--min-lib", type=int, default=50); p.add_argument("--seed", type=int, default=20261209)
a = p.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True); t0 = time.time()
UNL = "Unlabelled"; scvi.settings.seed = a.seed; scvi.settings.num_threads = 8; acc = "gpu" if torch.cuda.is_available() else "cpu"
from lightning.pytorch.callbacks import Callback
class Tick(Callback):
    def on_train_epoch_end(self, trainer, pl_module): print("epoch", trainer.current_epoch + 1, round(time.time() - t0), "s", flush=True)
A = ad.read_h5ad(a.inp); A = A[:, A.var.hvg.to_numpy()].copy(); assert np.issubdtype(A.X.dtype, np.integer)
A = A[np.asarray(A.X.sum(1)).ravel() > 0].copy()
lk = A.obs.library_key.astype(str); n = lk.map(lk.value_counts()).astype(int).to_numpy()
A.obs["batch"] = np.where(n >= a.min_lib, A.obs.library_key.astype(str), A.obs.source.astype(str) + "::small_libraries")
isb = (A.obs.scope == "backbone").to_numpy()
A.obs["label_train"] = np.where(isb, A.obs.broad_lineage.astype(str), UNL)
B = A[isb].copy(); Qd = A[~isb].copy(); print("backbone", B.shape, "query", Qd.shape, flush=True)
scvi.model.SCVI.setup_anndata(B, batch_key="batch", labels_key="label_train")
m = scvi.model.SCVI(B, n_latent=30, n_layers=2, n_hidden=256, gene_likelihood="nb", dispersion="gene",
                    use_layer_norm="both", use_batch_norm="none", encode_covariates=True, dropout_rate=0.2)
m.train(max_epochs=a.epochs, batch_size=a.batch_size, accelerator=acc, devices=1, train_size=0.9, early_stopping=True, enable_progress_bar=False, callbacks=[Tick()])
np.save(out/"X_scVI_backbone.npy", m.get_latent_representation(batch_size=8192).astype(np.float32)); m.save(str(out/"scvi_model"), overwrite=True, save_anndata=False)
print("scVI done", round(time.time() - t0), "s", flush=True)
s = scvi.model.SCANVI.from_scvi_model(m, unlabeled_category=UNL, labels_key="label_train")
s.train(max_epochs=a.scanvi_epochs, n_samples_per_label=200, batch_size=a.batch_size, accelerator=acc, devices=1, enable_progress_bar=False, callbacks=[Tick()])
s.save(str(out/"scanvi_model"), overwrite=True, save_anndata=False); print("scANVI done", round(time.time() - t0), "s", flush=True)
def collect(model, D):
    Z = model.get_latent_representation(D, batch_size=8192).astype(np.float32); P = model.predict(D, soft=True, batch_size=8192)
    o = D.obs[["source", "shard", "library_key", "batch", "scope", "tissue_class", "capture_scope", "broad_lineage"]].copy()
    o["pred_lineage"] = P.idxmax(1).to_numpy(); o["pred_prob"] = P.max(1).to_numpy().astype(np.float32); return Z, o
Zb, ob = collect(s, B); parts = [(Zb, ob)]
if Qd.n_obs:
    q = scvi.model.SCANVI.load_query_data(Qd, s, freeze_dropout=True)
    q.train(max_epochs=a.query_epochs, batch_size=a.batch_size, accelerator=acc, devices=1, plan_kwargs=dict(weight_decay=0.0), enable_progress_bar=False, callbacks=[Tick()])
    q.save(str(out/"scanvi_query_model"), overwrite=True, save_anndata=False); parts.append(collect(q, Qd)); print("query mapped", round(time.time() - t0), "s", flush=True)
Z = np.vstack([z for z, _ in parts]); O = pd.concat([o for _, o in parts]); np.save(out/"X_scANVI.npy", Z); O.to_csv(out/"cell_predictions_private.tsv.gz", sep="\t")
rows = []
for (scope, src), d in O[O.broad_lineage.astype(str) != UNL].groupby(["scope", "source"], observed=True):
    ok = d.pred_lineage.astype(str) == d.broad_lineage.astype(str); rec = ok.groupby(d.broad_lineage.astype(str)).mean()
    rows.append(dict(scope=scope, source=src, labels_seen_by_model=scope == "backbone", labelled_cells=len(d), labels=len(rec), accuracy=round(float(ok.mean()), 4),
                     balanced_accuracy=round(float(rec.mean()), 4), worst_label=rec.idxmin(), worst_recall=round(float(rec.min()), 4)))
E = pd.DataFrame(rows); E.to_csv(out/"lineage_agreement_by_scope_source.tsv", sep="\t", index=False); print(E.to_string(), flush=True)
pd.crosstab([O.scope, O.broad_lineage.astype(str)], O.pred_lineage).to_csv(out/"lineage_confusion_by_scope.tsv", sep="\t")
pd.crosstab([O.scope, O.source.astype(str)], O.pred_lineage).to_csv(out/"predicted_lineage_by_scope_source.tsv", sep="\t")
from sklearn.neighbors import NearestNeighbors
rng = np.random.default_rng(a.seed); ix = rng.choice(len(O), min(len(O), 150000), replace=False); so = O.source.astype(str).to_numpy()[ix]
nn = NearestNeighbors(n_neighbors=31).fit(Z[ix]).kneighbors(Z[ix], return_distance=False)[:, 1:]; other = (so[nn] != so[:, None]).mean(1)
mix = pd.DataFrame({"source": so, "scope": O.scope.astype(str).to_numpy()[ix], "lineage": O.pred_lineage.to_numpy()[ix], "other": other})
pd.concat([mix.groupby(k).other.mean().round(4).rename("other_source_neighbour_fraction").reset_index().rename(columns={k: "group"}).assign(by=k) for k in ("source", "scope", "lineage")]).to_csv(out/"mixing.tsv", sep="\t", index=False)
json.dump(dict(backbone_cells=int(B.n_obs), query_cells=int(Qd.n_obs), genes=int(A.n_vars), backbone_batches=int(B.obs.batch.nunique()), query_batches=int(Qd.obs.batch.nunique()) if Qd.n_obs else 0,
               scvi_epochs_run=len(m.history["elbo_train"]), scvi=scvi.__version__, accelerator=acc, low_confidence_fraction=round(float((O.pred_prob < 0.8).mean()), 4),
               mean_other_source_neighbour_fraction=round(float(other.mean()), 4), seconds=round(time.time() - t0)), open(out/"receipt.json", "w"), indent=1)
print(open(out/"receipt.json").read())
