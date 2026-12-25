"""Stage A4: Converged, strictly label-free scVI backbone training + scArches query mapping.

Fixes P0-1 & P0-2:
  - Asserts zero HVG∩marker and zero HVG∩SEX overlap before training.
  - Trains label-free scVI on backbone to validation-ELBO convergence (max_epochs=150,
    early_stopping_patience=15, batch_size=4096, dropout_rate=0.1, num_workers=4).
  - Maps query/reference cells via scArches surgery (max_epochs=40, early_stopping_patience=8).
  - Saves full per-epoch train/validation ELBO histories and convergence diagnostics.
"""
import argparse
import json
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scvi
import torch
from lightning.pytorch.callbacks import Callback

SEX_GENES = {
    "XIST", "TSIX", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y",
    "ZFY", "RPS4Y1", "NLGN4Y", "KDM6A", "RPS4X", "EIF1AX",
}


class EpochLogger(Callback):
    def __init__(self, tag: str, t0: float):
        self.tag = tag
        self.t0 = t0

    def on_train_epoch_end(self, trainer, pl_module):
        ep = trainer.current_epoch + 1
        m = trainer.callback_metrics
        tr = float(m["elbo_train"]) if "elbo_train" in m else float("nan")
        va = float(m["elbo_validation"]) if "elbo_validation" in m else float("nan")
        if ep <= 5 or ep % 5 == 0:
            print(f"[{self.tag}] epoch={ep} elbo_train={tr:.2f} elbo_val={va:.2f} elapsed={round(time.time() - self.t0)}s", flush=True)


def save_history(model, path: Path) -> dict:
    hist = model.history
    cols = {}
    for k in ("elbo_train", "elbo_validation", "reconstruction_loss_train", "reconstruction_loss_validation", "kl_local_train", "kl_local_validation"):
        if k in hist:
            s = hist[k]
            cols[k] = np.asarray(s.iloc[:, 0] if hasattr(s, "iloc") else s, dtype=float)
    n = max((len(v) for v in cols.values()), default=0)
    df = pd.DataFrame({"epoch": np.arange(1, n + 1)})
    for k, v in cols.items():
        if len(v) == n:
            df[k] = v
    df.to_csv(path, sep="\t", index=False)
    stats = {"epochs_run": int(n)}
    if "elbo_validation" in df.columns and len(df) >= 2:
        va = df["elbo_validation"].dropna().to_numpy()
        stats["val_elbo_first"] = round(float(va[0]), 3)
        stats["val_elbo_best"] = round(float(va.min()), 3)
        stats["val_elbo_last"] = round(float(va[-1]), 3)
        if len(va) >= 11:
            stats["val_elbo_rel_change_last10"] = round(float((va[-1] - va[-11]) / max(abs(va[-11]), 1.0)), 6)
    return stats


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("in_h5ad")
    ap.add_argument("out_dir")
    ap.add_argument("--epochs", type=int, default=150)
    ap.add_argument("--patience", type=int, default=15)
    ap.add_argument("--query-epochs", type=int, default=40)
    ap.add_argument("--query-patience", type=int, default=8)
    ap.add_argument("--batch-size", type=int, default=4096)
    ap.add_argument("--dropout", type=float, default=0.1)
    ap.add_argument("--min-lib", type=int, default=50)
    ap.add_argument("--num-workers", type=int, default=4)
    ap.add_argument("--seed", type=int, default=20261217)
    ap.add_argument("--query-only", action="store_true", help="Reuse saved scvi_backbone_model and re-run query scArches surgery only")
    args = ap.parse_args()

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    scvi.settings.seed = args.seed
    scvi.settings.num_threads = 8
    torch.set_float32_matmul_precision("medium")
    acc = "gpu" if torch.cuda.is_available() else "cpu"

    print(f"[A4] Loading {args.in_h5ad} (acc={acc}, scvi={scvi.__version__})...", flush=True)
    A = ad.read_h5ad(args.in_h5ad)

    # Hard leak-free & integer-count checks before touching the model
    assert not (A.var["hvg"] & A.var["marker"]).any(), "FATAL: HVG-marker leakage present in input h5ad!"
    assert not (A.var["hvg"] & A.var["gene_symbol"].astype(str).isin(SEX_GENES)).any(), "FATAL: SEX gene present in HVG!"
    A = A[:, A.var["hvg"].to_numpy()].copy()
    assert np.issubdtype(A.X.dtype, np.integer), f"Expected integer counts, got {A.X.dtype}"
    nz_cells = np.asarray(A.X.sum(axis=1)).ravel() > 0
    dropped_zero_hvg = int((~nz_cells).sum())
    if dropped_zero_hvg:
        print(f"[A4] Dropping {dropped_zero_hvg} cells with 0 counts across the {A.n_vars} HVGs", flush=True)
        A = A[nz_cells].copy()

    lk = A.obs["library_key"].astype(str)
    counts_per_lib = lk.map(lk.value_counts()).astype(int).to_numpy()
    A.obs["batch"] = np.where(counts_per_lib >= args.min_lib, lk, A.obs["source"].astype(str) + "::small_libraries")

    isb = (A.obs["scope"] == "backbone").to_numpy()
    B = A[isb].copy()
    Q = A[~isb].copy()
    del A
    print(f"[A4] backbone={B.shape} ({B.obs['batch'].nunique()} batches) | query={Q.shape} ({Q.obs['batch'].nunique()} batches)", flush=True)

    # 1. Train (or reload) label-free backbone scVI
    if args.query_only:
        print("[A4] --query-only: reloading saved scvi_backbone_model...", flush=True)
        m = scvi.model.SCVI.load(str(out / "scvi_backbone_model"), adata=B)
        Zb = np.load(out / "X_scVI_backbone.npy")
        old_rc = json.loads((out / "receipt.json").read_text()) if (out / "receipt.json").exists() else {}
        bb_stats = old_rc.get("backbone_training", {"reloaded": True})
    else:
        scvi.model.SCVI.setup_anndata(B, batch_key="batch")
        m = scvi.model.SCVI(
            B,
            n_latent=30,
            n_layers=2,
            n_hidden=256,
            gene_likelihood="nb",
            dispersion="gene",
            use_layer_norm="both",
            use_batch_norm="none",
            encode_covariates=True,
            dropout_rate=args.dropout,
        )
        m.train(
            max_epochs=args.epochs,
            batch_size=args.batch_size,
            accelerator=acc,
            devices=1,
            train_size=0.9,
            early_stopping=True,
            early_stopping_patience=args.patience,
            early_stopping_monitor="elbo_validation",
            datasplitter_kwargs={"num_workers": args.num_workers},
            enable_progress_bar=False,
            callbacks=[EpochLogger("backbone", t0)],
        )
        bb_stats = save_history(m, out / "training_history_backbone.tsv")
        m.save(str(out / "scvi_backbone_model"), overwrite=True, save_anndata=False)
        Zb = m.get_latent_representation(batch_size=8192).astype(np.float32)
        np.save(out / "X_scVI_backbone.npy", Zb)
        pd.Series(B.obs_names.to_numpy()).to_csv(out / "backbone_cell_order_private.txt.gz", index=False, header=False)
        print(f"[A4] Backbone done: {bb_stats} ({round(time.time() - t0)}s)", flush=True)

    # 2. Map query + reference cells via scArches surgery with full KL weight (no KL warmup reset!)
    q = scvi.model.SCVI.load_query_data(Q, m, freeze_dropout=True)
    q.train(
        max_epochs=args.query_epochs,
        batch_size=args.batch_size,
        accelerator=acc,
        devices=1,
        train_size=0.9,
        early_stopping=True,
        early_stopping_patience=args.query_patience,
        early_stopping_monitor="elbo_validation",
        datasplitter_kwargs={"num_workers": args.num_workers},
        plan_kwargs={"weight_decay": 0.0, "n_epochs_kl_warmup": None, "n_steps_kl_warmup": None},
        enable_progress_bar=False,
        callbacks=[EpochLogger("query", t0)],
    )
    q_stats = save_history(q, out / "training_history_query.tsv")
    q.save(str(out / "scvi_query_model"), overwrite=True, save_anndata=False)
    Zq = q.get_latent_representation(batch_size=8192).astype(np.float32)
    Z_all = np.vstack([Zb, Zq])
    order_all = np.concatenate([B.obs_names.to_numpy(), Q.obs_names.to_numpy()])
    assert len(order_all) == len(Z_all) and pd.Index(order_all).is_unique

    np.save(out / "X_scVI_all.npy", Z_all)
    pd.Series(order_all).to_csv(out / "cell_order_private.txt.gz", index=False, header=False)

    receipt = dict(
        backbone_cells=int(B.n_obs),
        query_cells=int(Q.n_obs),
        total_cells=int(len(Z_all)),
        dropped_zero_hvg_cells=int(dropped_zero_hvg),
        genes_hvg=int(B.n_vars),
        latent_dim=int(Z_all.shape[1]),
        backbone_batches=int(B.obs["batch"].nunique()),
        query_batches=int(Q.obs["batch"].nunique()),
        batch_size=int(args.batch_size),
        dropout_rate=float(args.dropout),
        labels_used="none (strictly label-free scVI)",
        backbone_training=bb_stats,
        query_training=q_stats,
        scvi_version=scvi.__version__,
        accelerator=acc,
        seed=int(args.seed),
        seconds=round(time.time() - t0, 1),
    )
    (out / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print("[A4] DONE:", json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
