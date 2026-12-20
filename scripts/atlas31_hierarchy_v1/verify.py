"""Audit the overlay against row IDs, missing evidence, and available author labels."""
import pandas as pd,numpy as np,json
from pathlib import Path
from sklearn.metrics import precision_recall_fscore_support
df=pd.read_pickle('screen/cohort.pkl')
out=pd.read_pickle('candidate_private.pkl')
assert out.row.equals(df.row) and out.row.is_unique and (out.l2_label==df.l2_label).all()
p=json.load(open('panels.json'))
print('rows',len(out),'QC',out.qc.sum(),'sensitive',out.route_sensitive.sum())
anypass=np.zeros(len(df),bool)
results=[]
for k in p:
    if k=='States':continue
    b=Path(k)
    t=np.load(b/'transfer.npz')
    gate=t['pass_gate']
    m=out[k+'_candidate'].notna() & out[k+'_candidate'].ne('unresolved')
    assert np.array_equal(np.where(m)[0],t['ix'][gate])
    assert not (m&(out.qc|out.route_sensitive)).any()
    anypass|=m.values
    choice=json.load(open(b/'choice.json'))
    grid=pd.read_csv(b/'grid.tsv',sep='\t')
    assert len(grid)==192
    labels=out[k+'_candidate']
    for name in labels.cat.categories:
        if name=='unresolved':continue
        y=df.loc[labels==name]
        a=y[y.split=='source']
        h=y[y.split=='patient']
        results.append([name,len(y),y.source.nunique(),y.patient_id.nunique(),y.oncotree_code.nunique(),
                        y.source.value_counts(normalize=True).max(),len(a),a.source.nunique(),len(h),h.patient_id.nunique()])
print('anypass',anypass.sum(),'rejected nonQC',sum(~anypass&~out.qc.values))
t=pd.DataFrame(results,columns='name cells sources patients cancers top_source hold_sources_cells hold_sources hold_patients_cells hold_patients'.split())
t.to_csv('candidate_support.tsv',sep='\t',index=False)
print(t.to_string(index=False))
# Exact synonym rules only. Broad author labels cannot verify detailed states.
mapped={'gran':({'neutrophils':'Neutrophil','neutrophil':'Neutrophil','mastcells':'Mast','mast':'Mast'},'Gran'),
 'mural':({'pericytes':'Pericyte','pericyte':'Pericyte','smoothmusclecells':'SMC','smc':'SMC'},'Mural'),
 'tnk':({'cd4t':'CD4_T','cd4tcells':'CD4_T','cd8t':'CD8_T','cd8tcells':'CD8_T','nk':'NK','nkcells':'NK'},'TNK'),
 'dc':({'cdc1':'cDC1','cdc2':'cDC2','pdc':'pDC','plasmacytoiddendriticcells':'pDC'},'DC'),
 'b':({'naiveb':'Naive','naivebcells':'Naive','memoryb':'Memory','memorybcells':'Memory','gcb':'GC'},'B')}
a=df.author_cell_type.astype('string').str.lower().str.replace('[^a-z0-9]','',regex=True)
metrics=[]
for _,(lookup,k) in mapped.items():
    truth=a.map(lookup)
    for split in ['source','patient']:
        keep=(df.split==split)&truth.notna()&out[k+'_candidate'].notna()
        y=truth[keep].values
        pred=out.loc[keep,k+'_candidate'].astype(str).str.split('.').str[-1].values
        if len(y)==0:continue
        for name in sorted(set(y)):
            pr,rc,f1,sup=precision_recall_fscore_support(y,pred,labels=[name],zero_division=0)
            metrics.append([split,k,name,int(sup[0]),int((pred==name).sum()),int((pred[y==name]=='unresolved').sum()),pr[0],rc[0],f1[0]])
pd.DataFrame(metrics,columns='split branch name labeled predicted rejected precision recall f1'.split()).to_csv('author_overlap.tsv',sep='\t',index=False)
print('PASS verify')
