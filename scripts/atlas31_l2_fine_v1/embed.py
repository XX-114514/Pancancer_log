"""Harmony (on PCA, batch=source x chemistry) or scVI (raw HVG counts, batch=source, chemistry covariate).
Settings copied from the myeloid pilot so arms differ only in the gene space."""
from base2 import *
c, name = sys.argv[1], sys.argv[2]; D = cdir(c)
obs = pd.read_pickle(D / 'obs.pkl')[['source', 'chem']].astype(str)
obs['source_chem'] = obs.source + '_' + obs.chem
obs.index = obs.index.astype(str)
if name == 'Harmony':
    import harmonypy as hm
    pc = np.load(D / 'PCA.npy')
    z = hm.run_harmony(pc, obs, 'source_chem', theta=2, nclust=50, ncores=12, random_state=31, max_iter_harmony=15).Z_corr
    if z.shape == pc.T.shape: z = z.T
elif name == 'scVI':
    import scvi, torch, anndata as ad
    assert torch.cuda.is_available()
    torch.set_num_threads(6)
    scvi.settings.seed = 31
    v = ad.AnnData(sp.load_npz(D / 'counts_hvg.npz').tocsr(), obs=obs, var=pd.DataFrame(index=np.load(D / 'hvg3000.npy')))
    scvi.model.SCVI.setup_anndata(v, batch_key='source', categorical_covariate_keys=['chem'])
    m = scvi.model.SCVI(v, n_latent=35, n_layers=2, gene_likelihood='nb')
    epochs = int(min(30, max(10, round(30 * 700000 / v.n_obs))))
    print('training', v.shape, 'epochs', epochs, flush=True)
    m.train(max_epochs=epochs, batch_size=2048, train_size=.95, validation_size=.05, accelerator='gpu', devices=1,
            early_stopping=True, early_stopping_patience=5, check_val_every_n_epoch=1, enable_progress_bar=False,
            default_root_dir=str(D / 'training'))
    m.save(str(D / 'scvi_model'), save_anndata=False, overwrite=True)
    for k, val in m.history.items(): val.to_csv(D / f'scvi_history_{k}.tsv', sep='\t')
    z = m.get_latent_representation(batch_size=4096)
z = np.asarray(z, dtype='f')
assert z.shape == (len(obs), 35) and np.isfinite(z).all()
np.save(D / (name + '.npy'), z)
print('PASS', c, name, z.shape)
