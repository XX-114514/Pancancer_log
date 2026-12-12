"""Run from the project runs directory. Source-blocked exploratory bipartite analysis."""
from pathlib import Path
import re
import numpy as np
import pandas as pd
import networkx as nx
from scipy.stats import spearmanr

out = Path(__file__).resolve().parent
base = Path("20261207_integration_v2_tumor_covarnet_v1")
alt = Path("20261209_integration_v2_tumor_covarnet_robustness_v1/outputs/variants/posfrac24")
orig = base / "outputs/gavish2023/covarnet/tumor_units"
fold = pd.read_table("20261212_T43_covarnet_loso_v1/folds.tsv").set_index("source").fold
genes = pd.read_table(base/"resources/gavish2023/gavish2023_malignant_MPs_long.tsv")
sets = {int(re.match(r"MP(\d+)",name)[1]): set(g.gene) for name,g in genes.groupby("mp")}
meta = pd.read_table(orig/"unit_metadata.tsv",index_col=0)
meta.index = meta.index.astype(str).str.removeprefix("unit:")
assert meta.index.is_unique and len(meta)==901
def read(d):
    frame = pd.read_table(d/"frequency.tsv",index_col=0).iloc[:,1:].T
    frame.index = frame.index.str.removeprefix("unit:")
    return frame.loc[meta.index]

pos, old = read(alt), read(orig)
np.testing.assert_allclose(pos.iloc[:,:44],old.iloc[:,:44])
mps = list(pos.columns[44:68])
ids = [int(p[6:8]) for p in mps]
tme = list(pos.columns[:44])
caf, tip, tex, treg = "Str_CAF-inflam_CXCL8","Endo_tip_ESM1","CD8T_Tex_LAG3","CD4T_Treg_FOXP3"
pairs = np.triu_indices(24,1)
overlap = np.array([len(sets[ids[i]] & sets[ids[j]]) for i,j in zip(*pairs)])
source = meta.source.to_numpy()
folds = meta.source.map(fold).to_numpy()
assert np.isfinite(folds).all()
def groups(s):
    return [np.flatnonzero(s==name) for name in np.unique(s)]
def center(a,s):
    b=a.copy()
    for g in groups(s):
        b[g]-=b[g].mean(0)
    return b
def norm(a):
    return a/np.maximum(np.linalg.norm(a,axis=0),1e-12)
def project(x,mode,train):
    z=x/np.maximum(x[train].std(0),1e-12)
    if mode=="pc":
        v=np.linalg.svd(z[train],full_matrices=False)[2][0]
        z=z-np.outer(z@v,v)
    return z

prev=Path('20261213_T47_spatial_v1')
from pathlib import Path
import numpy as np,pandas as pd,anndata as ad,scipy.sparse as sp
root=Path('../data_expansion_20260909/processed')
out=Path(__file__).resolve().parent

last=Path('20261213_T48_v1')

from scipy.stats import false_discovery_control
s=pd.read_pickle(Path('20261213_T410_v1')/'frozen_PRIVATE.pkl')
sc=pd.read_pickle(Path('20261213_T410_v1')/'scrub_PRIVATE.pkl').iloc[s.idx].reset_index(drop=True)
s['scrub']=sc.score;s['rank']=sc['rank'];s['doublet']=sc.call
s=s[s.scrub.notna()].copy()
var=ad.read_h5ad(prev/'mac_PRIVATE.h5ad',backed='r').var_names
X=sp.load_npz(Path('20261213_T410_v1')/'corrected_PRIVATE.npz')[s.idx.values]
D=X.sum(1).A1
x=(sp.diags(1e4/np.maximum(D,1))@X).tocsr();x.data=np.log1p(x.data)
genes='PLIN2 SLC2A3 SLAMF9 INHBA MXI1 RALA SH3BP5 FCGR2B ZNF395 SERPINE1 C15ORF48 NUPR1'.split()
def score(gs):
 ix=var.get_indexer(gs);assert ix.min()>=0
 z=center(x[:,ix].toarray().astype(float),s.src.values)
 return np.clip(z/np.maximum(.1,z.std(0)),-5,5).mean(1)
nr='SPP1 SIGLEC12 RNASE1 PTGS2 OSM MT1H MT1G MT1E IL1R2 CXCL1 CCL8 CCL7'.split()
print('NR genes',[i for i in nr if i in var])
s['NR']=score([i for i in nr if i in var])
s['inflammatory2']=score('CXCL8 IL1B CXCL2 CXCL3'.split())
s['inhba']=score(['INHBA'])
s['lipid2']=score('APOE TREM2 LPL CD9 GPNMB'.split())
s['corrected']=score(genes);s['innate']=score('SLAMF9 FCGR2B C15ORF48'.split())
s['minus']=score([i for i in genes if i not in ['INHBA','PLIN2','SERPINE1']])
s['keepSPP1']=X[:,var.get_loc('SPP1')].toarray().ravel()>=.5
s['epi2']=(X[:,var.isin('EPCAM KRT8 KRT18 KRT19 KRT7 CLDN4 MUC1 SFTPA1 SFTPB SFTPC NAPSA'.split())]>=.5).sum(1).A1
s.groupby('cluster')[['epi','epi2','myeloid','decont','doublet','scrub','nonmal','keepSPP1','corrected','innate']].mean().assign(n=s.groupby('cluster').size()).to_csv(out/'diag.tsv',sep='\t')
keys=pd.read_table(prev/'keys_PRIVATE.tsv',dtype=str).drop_duplicates('unit').set_index('unit')
mac=pd.read_table('20261212_T45_heterogeneity_myeloid_v1/mac_PRIVATE.tsv',index_col=0).mac
rng=np.random.default_rng(410);rows=[]
clean=s.nonmal&(s.decont<=.1)&(s.epi<2)&(s.myeloid>=5)&(s.doublet==0)&(s.depthRank<=.95)&s.keepSPP1

from sklearn.metrics import roc_auc_score
s['CXCL9']=score(['CXCL9'])
s['polarity']=score(['SPP1'])-s.CXCL9
s['apc2']=score(['HLA-DRA','HLA-DPA1','CD74'])
res=[]
for t in ['NR','inflammatory2','lipid2','polarity','CXCL9','apc2','corrected','minus']:
 q=s.groupby('src',observed=True)[t].rank(pct=True)>.75
 res.append([t,roc_auc_score(s.cluster,s[t]),q[s.cluster].mean(),q[~s.cluster].mean(),s.loc[q,'cluster'].mean(),s[t].corr(s.corrected)])
pd.DataFrame(res,columns='state auc top_in_candidate top_in_other candidate_in_top r'.split()).to_csv(out/'states.tsv',sep='\t',index=False)
u=pd.read_pickle(last/'pred_PRIVATE.pkl')
T=u.groupby('unit',observed=True)[['Tph','Tex','Treg','Tphhard','Texhard','Treghard']].mean()
T[['CD4','CD8']]=u.groupby('unit',observed=True)[['CD4','CD8']].sum()
T=T.join(pd.read_table(prev/'split_PRIVATE.tsv',index_col=0))
for mode,mask in [('all',s.decont.notna()),('clean',clean),('exclude207422',s.src.ne('GSE207422')),('min5',s.decont.notna()),('hard',s.decont.notna())]:
 d=s[mask];a=d.groupby('unit',observed=True).mean(numeric_only=True)
 a['coreN']=d.groupby('unit',observed=True).size()
 a=a.join(keys[['source','patient_id','patient_id_rule']]).join(T);a['Hyp']=pos[mps[ids.index(6)]]
 a=a[(mac.reindex(a.index)>=20)&(meta.malignant_cells.reindex(a.index)>=50)&(a.patient_id_rule!='assumed_one_unit_per_patient')&(a.coreN>=(5 if mode=='min5' else 10))&(a.CD4>=20)&(a.CD8>=20)]
 h=a.groupby(['source','patient_id']).mean(numeric_only=True).reset_index()
 h=h[h.groupby('source').source.transform('size')>=3]
 src=h.source.values;gs=groups(src);perm=np.empty((9999,len(h)),int)
 for g in gs:perm[:,g]=g[rng.random((len(perm),len(g))).argsort(1)]


 if mode!='all':continue
 h.to_pickle(out/'patient_PRIVATE.pkl')
from scipy.stats import t as tdist
def fit(d,k,model):
 src=d.source.values;G=pd.get_dummies(src,dtype=float).values
 def std(y):
    v=center(y,src);return v/v.std(0)
 def val(n):
    x=d[n]
    if model=='rank':x=x.groupby(d.source).rank(pct=True)
    if model=='logit':x=np.log((x.clip(.001,.999))/(1-x.clip(.001,.999)))
    return std(x.values)
 x=val(k);t=val('Tex')
 Y=np.column_stack([val('Treg'),val('Tph')])
 Y=np.c_[Y,Y[:,0]-Y[:,1]]
 Z=np.c_[G,x,t]
 if model=='sourceSlopes':Z=np.c_[G,x[:,None]*G,t[:,None]*G]
 if model=='NR':Z=np.c_[Z,val('NR'),t*val('NR')]
 if model=='hyp':Z=np.c_[Z,val('Hyp'),t*val('Hyp')]
 if model=='quadratic':Z=np.c_[Z,x*x,t*t]
 if model=='depth':Z=np.c_[Z,std(np.log(d[['CD4','CD8','coreN']].values))]
 V=np.c_[Z,t*x];P=np.linalg.pinv(V)
 B=P@Y;res=Y-V@B
 hat=(V@P).diagonal()
 se=np.linalg.norm(P[-1,:,None]*res/np.maximum(.00001,1-hat[:,None]),axis=0)
 return B[-1],2*tdist.sf(abs(B[-1])/se,len(d)-np.linalg.matrix_rank(V)),hat.max(),se
h=pd.read_pickle(out/'patient_PRIVATE.pkl').reset_index(drop=True)
for k in ['cluster','corrected']:
 for model in ['base','rank','logit','depth','sourceSlopes','quadratic','NR','hyp']:
    if model=='logit' and k=='corrected':continue
    b,p,hat,se=fit(h,k,model)
    for t,a,v,s0 in zip(['Treg','Tph','difference'],b,p,se):rows.append([k,model,t,len(h),a,v,hat,s0])
 for so in sorted(set(h.source)):
    z=h[h.source!=so];b,p,hat,se=fit(z,k,'base')
    for t,a,v,s0 in zip(['Treg','Tph','difference'],b,p,se):rows.append([k,'omit_'+so,t,len(z),a,v,hat,s0])
 print(k,'leave patient min/max',np.min([fit(h.drop(i),k,'base')[0] for i in h.index],0),np.max([fit(h.drop(i),k,'base')[0] for i in h.index],0))
r=pd.DataFrame(rows,columns='exposure model target n beta pHC3 maxHat se'.split())
print(r[r.target=='Treg'].round(3).to_string(index=False));r.to_csv(out/'robust.tsv',sep='\t',index=False)
