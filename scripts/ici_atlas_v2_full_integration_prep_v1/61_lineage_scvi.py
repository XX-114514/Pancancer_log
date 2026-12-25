"""Converged label-free scVI + optional Harmony comparator on a lineage subset
(plan: docs/ICI_ATLAS_V2_FULL_LINEAGE_FINE_ANNOTATION_PLAN_20261216.md).

Lessons from T/NK v1 embedded here:
- Default max_epochs = 200 with validation ELBO early stopping (patience = 15), rather than a hard 30-epoch cutoff.
- Optional --alt-harmony computes a Harmony (batch = source, theta = 2) embedding on the exact same HVG matrix and cell
  order, so step 65 can immediately quantify cross-embedding per-label recall before any downstream claims.

usage: 61_lineage_scvi.py --lineage NAME IN_H5AD OUT_DIR
       [--epochs 200] [--patience 15] [--batch-size 2048] [--min-lib 50] [--n-latent 30]
       [--alt-harmony ALT_DIR] [--skip-scvi] [--seed 20261216]"""
import json, argparse, time
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad

p = argparse.ArgumentParser()
p.add_argument("--lineage", required=True)
p.add_argument("inp"); p.add_argument("out")
p.add_argument("--epochs", type=int, default=200)
p.add_argument("--patience", type=int, default=15)
p.add_argument("--batch-size", type=int, default=2048)
p.add_argument("--dropout", type=float, default=0.1)
p.add_argument("--num-workers", type=int, default=4)
p.add_argument("--min-lib", type=int, default=50)
p.add_argument("--n-latent", type=int, default=30)
p.add_argument("--alt-harmony", default="", help="Optional output directory for Harmony (batch=source) comparator embedding")
p.add_argument("--harmony-pcs", type=int, default=50)
p.add_argument("--harmony-theta", type=float, default=2.0)
p.add_argument("--skip-scvi", action="store_true")
p.add_argument("--seed", type=int, default=20261216)
a = p.parse_args()

out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
t0 = time.time()
say = lambda *m: print(f"[{a.lineage}]", *m, round(time.time() - t0), "s", flush=True)

A = ad.read_h5ad(a.inp)
assert not (A.var.hvg & A.var.marker).any(), "FATAL: HVG-marker leakage present in input h5ad!"
if "program_gene" in A.var.columns:
    assert not (A.var.hvg & A.var.program_gene).any(), "FATAL: HVG-program_gene leakage present in input h5ad!"
A = A[:, A.var.hvg.to_numpy()].copy()
assert np.issubdtype(A.X.dtype, np.integer), f"Expected integer counts, got {A.X.dtype}"
nz = np.asarray(A.X.sum(1)).ravel() > 0
say("cells with zero HVG counts dropped:", int((~nz).sum()))
A = A[nz].copy()

lk = A.obs.library_key.astype(str)
n_lib = lk.map(lk.value_counts()).astype(int).to_numpy()
A.obs["batch"] = np.where(n_lib >= a.min_lib, lk, A.obs.source.astype(str) + "::small_libraries")
say("cells", A.n_obs, "genes", A.n_vars, "batches", A.obs.batch.nunique(), "sources", A.obs.source.nunique())

if not a.skip_scvi:
    import scvi, torch
    from lightning.pytorch.callbacks import Callback

    scvi.settings.seed = a.seed
    scvi.settings.num_threads = 8
    torch.set_float32_matmul_precision("medium")
    acc = "gpu" if torch.cuda.is_available() else "cpu"

    class Tick(Callback):
        def on_train_epoch_end(self, trainer, pl_module):
            ep = trainer.current_epoch + 1
            if ep <= 5 or ep % 5 == 0 or ep == a.epochs:
                m = {k: round(float(v), 2) for k, v in trainer.callback_metrics.items() if "elbo" in k}
                say("scVI epoch", ep, m)

    A_scvi = A.copy()
    scvi.model.SCVI.setup_anndata(A_scvi, batch_key="batch")
    m = scvi.model.SCVI(
        A_scvi, n_latent=a.n_latent, n_layers=2, n_hidden=256, gene_likelihood="nb", dispersion="gene",
        use_layer_norm="both", use_batch_norm="none", encode_covariates=True, dropout_rate=a.dropout
    )
    m.train(
        max_epochs=a.epochs, batch_size=min(a.batch_size, max(32, A_scvi.n_obs // 4)),
        accelerator=acc, devices=1, train_size=0.9,
        early_stopping=True, early_stopping_patience=a.patience, early_stopping_monitor="elbo_validation",
        datasplitter_kwargs={"num_workers": a.num_workers},
        enable_progress_bar=False, callbacks=[Tick()]
    )
    Z = m.get_latent_representation(batch_size=8192).astype(np.float32)
    np.save(out / f"X_scVI_{a.lineage}.npy", Z)
    pd.Series(A_scvi.obs_names).to_csv(out / "cell_order_private.txt.gz", index=False, header=False)
    m.save(str(out / "scvi_model"), overwrite=True, save_anndata=False)
    h = m.history
    hist_cols = {}
    for k in ("elbo_train", "elbo_validation", "reconstruction_loss_train", "reconstruction_loss_validation", "kl_local_train", "kl_local_validation"):
        if k in h:
            hist_cols[k] = [round(float(x), 4) for x in h[k].iloc[:, 0].tolist()]
    ep_run = len(hist_cols.get("elbo_train", []))
    pd.DataFrame({"epoch": np.arange(1, ep_run + 1), **{k: v for k, v in hist_cols.items() if len(v) == ep_run}}).to_csv(
        out / "training_history.tsv", sep="\t", index=False
    )
    va = hist_cols.get("elbo_validation", [])
    rel10 = round(float((va[-1] - va[-11]) / max(abs(va[-11]), 1.0)), 6) if len(va) >= 11 else None
    json.dump(dict(
        lineage=a.lineage, cells=int(A_scvi.n_obs), genes=int(A_scvi.n_vars),
        batches=int(A_scvi.obs.batch.nunique()), n_latent=a.n_latent,
        batch_size=int(min(a.batch_size, max(32, A_scvi.n_obs // 4))), dropout_rate=float(a.dropout),
        max_epochs=a.epochs, patience=a.patience, epochs_run=ep_run,
        converged_early_stop=bool(ep_run < a.epochs),
        val_elbo_first=va[0] if va else None,
        val_elbo_best=min(va) if va else None,
        val_elbo_last=va[-1] if va else None,
        val_elbo_rel_change_last10=rel10,
        scvi=scvi.__version__, accelerator=acc, labels_used="none (strictly label-free)",
        seconds=int(time.time() - t0)
    ), open(out / "receipt.json", "w"), indent=1)
    del A_scvi, m, Z
    say("scVI DONE epochs_run=", ep_run)

if a.alt_harmony:
    import scanpy as sc
    t_h = time.time()
    hout = Path(a.alt_harmony); hout.mkdir(parents=True, exist_ok=True)
    H = A.copy()
    H.X = H.X.astype(np.float32)
    sc.pp.normalize_total(H, target_sum=1e4)
    sc.pp.log1p(H)
    n_pcs = min(a.harmony_pcs, H.n_vars - 1, H.n_obs - 1)
    sc.tl.pca(H, n_comps=n_pcs, svd_solver="arpack", random_state=a.seed)
    X_pca = H.obsm["X_pca"].astype(np.float32)
    method = "pca_only_single_source"
    X_emb = X_pca
    if H.obs.source.nunique() > 1:
        import harmonypy as hm
        ho = hm.run_harmony(
            data_mat=np.asarray(X_pca, np.float64), meta_data=H.obs[["source"]].copy(),
            vars_use=["source"], theta=a.harmony_theta, lamb=1.0,
            max_iter_harmony=20, random_state=a.seed
        )
        Z_corr = np.asarray(ho.Z_corr)
        X_emb = (Z_corr.T if Z_corr.shape[0] != H.n_obs else Z_corr).astype(np.float32)
        method = "harmony_source"
    np.save(hout / f"X_harmony_{a.lineage}.npy", X_emb)
    pd.Series(H.obs_names).to_csv(hout / "cell_order_private.txt.gz", index=False, header=False)
    json.dump(dict(
        lineage=a.lineage, method=method, cells=int(H.n_obs), genes=int(H.n_vars),
        sources=int(H.obs.source.nunique()), n_pcs=int(n_pcs), theta=a.harmony_theta,
        seconds=int(time.time() - t_h)
    ), open(hout / "receipt.json", "w"), indent=1)
    say("Harmony DONE", method, X_emb.shape)

say("ALL DONE")
