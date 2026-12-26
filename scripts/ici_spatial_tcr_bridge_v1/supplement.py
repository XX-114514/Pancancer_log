"""Exploratory diagnostics after viewing bridge results."""
from bridge import *
from scipy.stats import spearmanr
groups=[]
for source,g in df.groupby('source'):
    y=g[['s_H2_Mye_CXCL9_IFN','rare20']].values
    groups.append((source,len(g),np.corrcoef(y.T)[0,1],spearmanr(*y.T).statistic))
r=np.array([g[2] for g in groups])
weights=np.array([g[1] for g in groups])-3
from scipy.stats import chi2
mu=np.average(np.arctanh(r),weights=weights)
Q=weights@((np.arctanh(r)-mu)**2)
print('heterogeneity',np.tanh(mu),Q,chi2.sf(Q,4),1-4/Q)
print('spearman',[(k,round(t,3)) for k,n,c,t in groups])
orig=w.copy()
w=w[w.n_libraries==1]
b=dict(blocks(build('main'),'rare20'))
if b:print('single',list(b),sum(map(len,b.values())),corr(np.vstack(list(b.values()))))
w=orig
for s in ['GSE315928','GSE232240']:
 if s=='GSE315928':
    g=pd.read_pickle(s+'.extra')
    g['ab']=g.IR_VJ_1_junction.astype('string')+'|'+g.IR_VDJ_1_junction.astype('string')
    g=g[g.ab.notna()]
    a=u.copy()
    base=pd.read_csv('cache/unit_cache_meta_private.tsv.gz',sep='\t').set_index('unit_id')
    base=base[base.source.eq(s)&base.is_true_ici&base.patient_verified&(base.cache_n_CD4_total>=20)&(base.cache_n_CD8_ab>=20)].join(v[scores[:1]])
    base['rare']=g.groupby('unit_id').ab.apply(lambda z:metric(z.value_counts().to_numpy(dtype=int))[0] if len(z)>=20 else np.nan)
    base=base.rename(columns={scores[0]:'tph','patient_key':'patient','phase_harmonised':'phase'})
    cols=['tph','rare']
 else:
    m=pd.read_csv(glob.glob('../20261214*wave*/downloads/GSE232240/x/*Meta*gz')[0],sep='\t',dtype=str)
    m=m[(m.cell_type=='CD8')&~m.pat_clone_ID.str.endswith('_NA')].copy()
    m['phase']=m.timepoint
    a=pd.read_csv(glob.glob('../20261226*external*/GSE232240.csv')[0])
    X=np.load(glob.glob('../20261226*external*/GSE232240.npz')[0])
    import json
    P=json.load(open(glob.glob('../20261226*external*/feature_contract.json')[0]))['legacy_candidates_contract']['programs']
    genes=list(X['genes'])
    genes[genes.index('WARS')]='WARS1'
    key=['patient','phase']
    base=a.pivot(index=key,columns='lineage',values='n')
    base=base[base[['8','4','M']].min(axis=1)>=20].copy()
    for label,l,k in [('tph','4','H1_CD4_Tph_CXCL13'),('mye','M','H2_Mye_CXCL9_IFN')]:
        ix=a.index[a.lineage==l]
        base[label]=pd.Series(X['E'][ix][:,[genes.index(h) for h in P[k]['genes']]].mean(1),index=a.loc[ix].set_index(key).index)
    base['rare']=m.groupby(key).pat_clone_ID.apply(lambda z:metric(z.value_counts().to_numpy(dtype=int))[0] if len(z)>=20 else np.nan)
    base=base.reset_index()
    cols=['tph','mye','rare']
 a=base.dropna(subset=cols).groupby(['phase','patient'])[cols].mean()
 change=(a.loc['post']-a.loc['pre']).dropna()
 print(s,len(change),change.corr().rare.values)
