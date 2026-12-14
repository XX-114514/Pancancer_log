"""scVI on the same 4,000 HVG raw integer counts, batch = source. Project recipe (latent30, 2x128, NB, 30 ep, KL warm-up 10)."""
import json, time, numpy as np, anndata as ad, pandas as pd, scvi, torch
from scipy import sparse
from common import *
t = time.time(); scvi.settings.seed = SEED
X = sparse.load_npz(D / 'counts_hvg.npz'); m = np.load(D / 'meta.npz')
a = ad.AnnData(X, obs=pd.DataFrame({'source': pd.Categorical.from_codes(m['source'], m['source_cats'])}))
scvi.model.SCVI.setup_anndata(a, batch_key='source')
model = scvi.model.SCVI(a, n_latent=30, n_layers=2, n_hidden=128, gene_likelihood='nb', dispersion='gene')
model.train(max_epochs=30, accelerator='gpu', devices=1, batch_size=2048, train_size=.9, early_stopping=False,
            plan_kwargs={'n_epochs_kl_warmup': 10}, enable_progress_bar=False, enable_checkpointing=False,
            default_root_dir=str(W / 'logs/scvi'))
assert str(next(model.module.parameters()).device).startswith('cuda')
z = np.asarray(model.get_latent_representation(batch_size=8192), np.float32); assert np.isfinite(z).all()
np.save(D / 'X_scvi.npy', z); model.save(str(W / 'models/scvi'), overwrite=True, save_anndata=False)
hist = {k: v.iloc[:, 0].astype(float).tolist() for k, v in model.history.items() if len(v)}
(W / 'logs/scvi_history.json').write_text(json.dumps(hist))
print('scvi done', z.shape, f'{time.time()-t:.0f}s', 'gpu_peak', torch.cuda.max_memory_allocated())
