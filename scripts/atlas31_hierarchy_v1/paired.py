"""Within-patient, within-site paired comparisons on validation splits, raw-count CPM."""
import sys,json
from pathlib import Path
from scipy import sparse as sp
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests
import numpy as np,pandas as pd
import os

df=pd.read_pickle('screen/cohort.pkl')
M=sp.load_npz('screen/marker_counts.npz')
names=np.load('screen/marker_names.npy')
av=np.load('screen/marker_availability.npy')
p=json.load(open('panels.json'))
L=Path(os.environ['L'])
site=pd.read_csv(L/'tissue_join_private.tsv.gz',sep='\t',usecols=['row','sampling_site'])
assert np.array_equal(site.row,np.arange(len(site)))
df['site']=site.sampling_site.values[df.row]
def test(k,ix,labels,comparisons,genes):
    sub=df.iloc[ix].copy()
    sub['cluster']=labels
    good=sub.split.isin(['source','patient'])&sub.patient_id.notna()&sub.site.notna()&sub.oncotree_code.notna()&(sub.cluster>=0)
    sub=sub[good]
    cols=['source','patient_id','oncotree_code','site','cluster']
    # aggregate counts and usable depth separately for each measured gene
    out=[]
    if len(sub):
        codes,keys=pd.factorize(pd.MultiIndex.from_frame(sub[cols]))
        T=pd.DataFrame(keys.tolist(),columns=cols)
        B=sp.csr_matrix((np.ones(len(codes)),(codes,np.arange(len(codes)))),shape=(len(keys),len(codes)))
        q=np.flatnonzero(np.isin(names,genes))
        count=(B@M[sub.index][:,q]).toarray()
        den=np.zeros_like(count)
        n=np.zeros_like(count)
        for j in range(0,len(sub),20000):
            a=slice(j,j+20000)
            ok=av[sub.unit.values[a]][:,q]
            den+=B[:,a]@(sub.umi.values[a,None]*ok)
            n+=B[:,a]@ok.astype(float)
        expr=np.log2(count*1e6/np.maximum(1,den)+1)
        expr[n<10]=np.nan
        for g,h in comparisons:
            P=T[T.cluster==g].reset_index().merge(T[T.cluster==h].reset_index(),on=cols[:-1])
            if len(P)<5:continue
            D=pd.DataFrame(expr[P.index_x]-expr[P.index_y],columns=names[q])
            D['patient']=P.patient_id
            D['source']=P.source
            Y=D.groupby(['source','patient']).median()
            for gene in Y:
                v=Y[gene].dropna()
                if len(v)<5:continue
                s=v.groupby(level=0).median()
                pv=wilcoxon(v,method='approx').pvalue if (v!=0).any() else 1.
                out.append([k,g,h,gene,len(v),len(s),float(v.median()),(s>0).mean(),pv])
    o=pd.DataFrame(out,columns='branch cluster neighbor gene patients sources median_log2fc positive_sources p'.split())
    if len(o):o['FDR']=multipletests(o.p,method='fdr_bh')[1]
    o.to_csv(k+'/paired.tsv',sep='\t',index=False)
    print(k,len(o),sum((o.FDR<.05)&(o.sources>=3)&(o.median_log2fc.abs()>=1)) if len(o) else 0)
if sys.argv[1]=='pilot':
    old=df.l2_label=='DC_cDC2_mregDC'
    ix=np.flatnonzero(old)
    rows=np.load(L/'Myeloid/rows.npy')
    z=np.load(L/'Myeloid/Harmony_leiden.npy')[np.searchsorted(rows,df.row.values[ix]),6]
    Path('pilot').mkdir(exist_ok=True)
    test('pilot',ix,z,[(28,18)],sum(p['DC'].values(),[])+p['States']['Migration'])
else:
    for k in p:
        if k=='States':continue
        t=np.load(k+'/transfer.npz')
        ix=t['ix']
        y=np.where(t['share']>=.6,t['cluster'],-1)
        b=Path(k)
        z=np.load(b/('PCA%d.npy'%min(3000,len(pd.read_csv(b/'rank.tsv',sep='\t')))))
        c=np.load(b/'candidate.npy')
        centers=np.vstack([z[c==j].mean(0) for j in np.unique(c)])
        dist=((centers[:,None]-centers[None])**2).sum(-1)
        np.fill_diagonal(dist,np.inf)
        comparisons=sorted({tuple(sorted((i,j))) for i in range(len(centers)) for j in np.argsort(dist[i])[:min(2,len(centers)-1)]})
        test(k,ix,y,comparisons,sum(p[k].values(),[])+sum(p['States'].values(),[]))
print('PASS paired')
