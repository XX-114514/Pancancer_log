"""A2 sections 7-8 fits. usage: fit.py RUN reference P1 fine | section GSM fine | sim P1_fine_null [SMOKE_EPOCHS]"""
import os,sys,json,hashlib,time
from pathlib import Path
import numpy as np,pandas as pd,scipy.sparse as sp,anndata as ad,torch,scvi,cell2location
from anndata.io import read_elem
import h5py
from cell2location.models import RegressionModel,Cell2location
from cell2location.utils.filtering import filter_genes
O=Path(sys.argv[1]);stage=sys.argv[2];a=sys.argv[3:];smoke=int(os.environ.get('SMOKE_EPOCHS','0'));torch.set_num_threads(4);SEED=2026123001;assert torch.cuda.is_available();T=time.time();ver=dict(torch=torch.__version__,cell2location=cell2location.__version__,scvi=scvi.__version__,numpy=np.__version__,anndata=ad.__version__)
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest();genes=lambda p:(O/f'inputs/genes_{p}.txt').read_text().split();common=(O/'inputs/common_genes.txt').read_text().split();NODES=set(pd.read_table(O/'scripts/mid_partition.tsv').cluster_node);MID=pd.read_table(O/'scripts/mid_partition.tsv',index_col=0).mid_group
suffix='_smoke' if smoke else ''
def fit(X,xy,names,genes_,lab,panel,tier,out,extra):
    inf=pd.read_csv(O/f'reference/{panel}_{tier}{suffix}/signatures_PRIVATE.tsv',sep='\t',index_col=0);inf=inf[[c for c in inf if c in lab or not c.startswith(('Malignant_','Epithelial_'))]];j=pd.Index(genes_).get_indexer(inf.index);assert (j>=0).all();X=sp.csr_matrix(X[:,j],dtype=np.float32);keep=np.asarray(X.sum(1)).ravel()>0;X=X[keep];xy=np.asarray(xy)[keep];names=[n for n,z in zip(names,keep) if z];extra=dict(extra,zero_spots_dropped=int((~keep).sum()));assert np.array_equal(X.data,np.rint(X.data))
    b=ad.AnnData(X,obs=pd.DataFrame(index=names),var=pd.DataFrame(index=inf.index));scvi.settings.seed=SEED;Cell2location.setup_anndata(b);m=Cell2location(b,cell_state_df=inf,N_cells_per_location=5,detection_alpha=20);m.train(max_epochs=smoke or 30000,batch_size=None,train_size=1,accelerator='gpu',enable_progress_bar=False)
    b=m.export_posterior(b,sample_kwargs={'num_samples':10 if smoke else 1000,'batch_size':b.n_obs});nm=list(b.uns['mod']['factor_names']);assert set(nm)==set(inf.columns);out.mkdir(parents=True)
    for s in ('means','q05'):
        v=b.obsm[s+'_cell_abundance_w_sf'].copy();v.columns=nm;assert np.isfinite(v.values).all() and (v.values>=0).all();v.to_csv(out/f'{s}_abundance_PRIVATE.tsv.gz',sep='\t')
    pd.DataFrame(xy,index=names,columns=['x','y']).to_csv(out/'coordinates_PRIVATE.tsv.gz',sep='\t');h=np.asarray(m.history['elbo_train'],float).ravel();np.save(out/'elbo.npy',h);assert np.isfinite(h).all() and len(h)>=(smoke or 30000)
    json.dump(dict(status='FIT_COMPLETE',seconds=time.time()-T,n_spots=b.n_obs,n_genes=b.n_vars,n_labels=len(nm),epochs=len(h),elbo_start=h[0],elbo_90pct=h[int(.9*len(h))-1],elbo_final=h[-1],gpu_gb=torch.cuda.max_memory_allocated()/2**30,version=ver,signature_sha=sha(O/f'reference/{panel}_{tier}{suffix}/signatures_PRIVATE.tsv'),**extra),open(out/'complete.json','w'),indent=1)
if stage=='reference':
    p,t=a;r=pd.read_table(O/f'inputs/ref_{t}_PRIVATE.tsv');rows=np.load(O/'inputs/cells_rows_PRIVATE.npy');M=sp.load_npz(O/'inputs/cells_PRIVATE.npz');g=genes(p);i=np.searchsorted(rows,r.row);assert np.array_equal(rows[i],r.row);X=M[i][:,pd.Index(common).get_indexer(g)].astype(np.float32);A=ad.AnnData(X,obs=pd.DataFrame({'node':r.label.values,'source':r.source.values},index=r.row.astype(str)),var=pd.DataFrame(index=g));n0=A.n_obs;zero=np.asarray(X.sum(1)).ravel()==0;assert not zero.any()
    A=A[:,filter_genes(A,cell_count_cutoff=5,cell_percentage_cutoff2=.03,nonz_mean_cutoff=1.12)].copy();scvi.settings.seed=SEED;RegressionModel.setup_anndata(A,batch_key='source',labels_key='node');m=RegressionModel(A);m.train(max_epochs=smoke or 250,batch_size=2500,train_size=1,accelerator='gpu',enable_progress_bar=False);A=m.export_posterior(A,sample_kwargs={'num_samples':10 if smoke else 1000,'batch_size':2500});n=list(A.uns['mod']['factor_names']);inf=A.varm['means_per_cluster_mu_fg'][['means_per_cluster_mu_fg_'+x for x in n]].copy();inf.columns=n;assert np.isfinite(inf.values).all() and (inf.values>=0).all() and set(n)==set(r.label)
    out=O/f'reference/{p}_{t}{suffix}';out.mkdir();inf.to_csv(out/'signatures_PRIVATE.tsv',sep='\t');h=np.asarray(m.history['elbo_train'],float).ravel();np.save(out/'elbo.npy',h);json.dump(dict(status='REFERENCE_COMPLETE',seconds=time.time()-T,cells=n0,labels=len(n),genes_in=len(g),genes=A.n_vars,epochs=len(h),elbo_90pct=h[int(.9*len(h))-1],elbo_final=h[-1],version=ver),open(out/'complete.json','w'),indent=1)
elif stage=='section':
    gsm,t=a;j=next(x for x in json.loads((O/'inputs/slice_jobs_PRIVATE.json').read_text()) if x['gsm']==gsm);A=ad.read_h5ad(j['path'],backed='r');k=np.flatnonzero((A.obs.gsm_id.astype(str)==gsm).values) if 'gsm_id' in A.obs else np.arange(A.n_obs)
    if gsm=='GSM9622953': assert 'in_tissue' not in A.obs or A.obs.in_tissue.isna().all()
    elif 'in_tissue' in A.obs: assert pd.to_numeric(A.obs.in_tissue.iloc[k]).eq(1).all()
    assert len(k)==j['n_spots'];z=A[k].to_memory();A.file.close();X=sp.csr_matrix(z.layers['counts'])[:,j['columns']];xy=np.asarray(z.obsm['spatial'])[:,:2].astype(float) if 'spatial' in z.obsm else z.obs[['pxl_col_in_fullres','pxl_row_in_fullres']].astype(float).values;assert np.isfinite(xy).all() and len(np.unique(xy,axis=0))==len(xy)
    fit(X,xy,[f'{gsm}_{i}' for i in range(len(k))],genes(j['panel']),{'Malignant_'+j['cancer'],'Epithelial_nonmalignant'},j['panel'],t,O/f'sections/{gsm}_{t}{suffix}',dict(gsm=gsm,tier=t))
elif stage=='sim':
    key=a[0];p,t,c=key.split('_');plan=pd.read_pickle(O/'inputs/sim_plans_PRIVATE.pkl')[key];rows=np.load(O/'inputs/cells_rows_PRIVATE.npy');M=sp.load_npz(O/'inputs/cells_PRIVATE.npz')[:,pd.Index(common).get_indexer(genes(p))];Xs,tr=[],[];grid=np.array([(i,j) for i in range(25) for j in range(40)],float)
    for r,q in enumerate(plan):
        i=np.searchsorted(rows,q['row']);assert np.array_equal(rows[i],q['row']);S=sp.csr_matrix((np.ones(len(i)),(q['spot'],i)),shape=(1000,len(rows)));Y=(S@M).toarray().astype(np.int64);rng=np.random.default_rng(q['down_seed']);tot=Y.sum(1);assert (tot>0).all();Xs.append(sp.csr_matrix(np.array([rng.multinomial(min(tot[s],q['depth'][s]),Y[s]/tot[s]) if tot[s]>q['depth'][s] else Y[s] for s in range(1000)])))
        tr.append(pd.crosstab(pd.Series(q['spot'],name='spot'),pd.Series(q['label'])).reindex(range(1000),fill_value=0).set_axis([f'r{r}_{s}' for s in range(1000)]))
    truth=pd.concat(tr).fillna(0).astype(int);lab={l for l in truth if l.startswith(('Malignant_','Epithelial_'))}|{'Epithelial_nonmalignant'};js=json.loads((O/'inputs/slice_jobs_PRIVATE.json').read_text());lab|={'Malignant_'+x['cancer'] for x in js if x['panel']==p}
    if t=='mid': truth=truth.T.groupby(lambda x:MID.get(x,x)).sum().T
    out=O/f'sim/{key}{suffix}';fit(sp.vstack(Xs).tocsr(),np.vstack([grid]*5),list(truth.index),genes(p),lab,p,t,out,dict(sim=key));truth.to_csv(out/'truth_PRIVATE.tsv.gz',sep='\t')
print('PASS',stage,a,round(time.time()-T))
