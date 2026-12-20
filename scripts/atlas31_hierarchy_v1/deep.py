import sys,os
import numpy as np,pandas as pd,anndata as ad
import torch,scvi
from pathlib import Path
torch.set_num_threads(3)
assert torch.cuda.is_available()
for arg in sys.argv[1:]:
    b=Path(arg)
    scvi.settings.seed=31
    v=np.load(b/'deep.npz')
    a=ad.AnnData(v['counts'].astype('f'),obs=pd.DataFrame({'source':v['source']}))
    scvi.model.SCVI.setup_anndata(a,batch_key='source')
    model=scvi.model.SCVI(a,n_latent=35,n_layers=2,gene_likelihood='nb')
    model.train(max_epochs=30,batch_size=512,train_size=.95,validation_size=.05,accelerator='gpu',devices=1,
                early_stopping=True,early_stopping_patience=5,check_val_every_n_epoch=1,enable_progress_bar=False,
                default_root_dir=str(b.resolve()/'training'))
    emb=model.get_latent_representation()
    assert np.isfinite(emb).all()
    np.save(b/'scVI.npy',emb)
    model.save(str(b/'scvi_model'),overwrite=False)
    print('PASS scvi',b)
