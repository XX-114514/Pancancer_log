"""Candidate cluster labels, patient and source checks. Never overwrite frozen annotations."""
import os, json,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests

df=pd.read_pickle('screen/cohort.pkl')
S=pd.read_pickle('screen/scores.pkl')
det=pd.read_pickle('screen/det.pkl')
panels=json.load(open('panels.json'))
ixunit=df.groupby('unit').indices
route=np.load('decision_sensitivity.npy')
assert np.array_equal(df.l1_label,route[:,0])
out=df[['row','l2_label','split']].copy()
out['route_sensitive']=np.any(route[:,3:]!=route[:,3,None],axis=1)
out['qc']=df.l2_label.astype(str).str.startswith('QC_')
reports=[]
for k in panels:
    if k=='States': continue
    b=Path(k)
    choice=json.load(open(b/'choice.json'))
    rr=choice['resolution']
    stab=pd.read_csv(b/f'stability{rr}.tsv',sep='\t')
    ix=np.load(b/'all.npy')
    ref=np.load(b/'sample.npy')
    ref=ref[df.split.values[ref]=='train']
    y=np.load(b/'candidate.npy')
    assert len(y)==len(ref)
    g=df.iloc[ix]
    pred=np.full(len(ix),-1,'i4')
    frac=np.zeros(len(ix),'f')
    for i in g.unit.unique():
        a,z=np.searchsorted(ix,[ixunit[i][0],ixunit[i][-1]+1])
        with np.load(f'transfer/{i}.npz') as f:
            nn=f[k]
        assert len(nn)==z-a
        valid=nn[:,0]>=0
        n=nn[valid]
        if not len(n):continue
        other=ref[n]!=ix[a:z][valid,None]
        near=y[n[other&(other.cumsum(1)<=25)].reshape(-1,25)]
        ct=np.zeros((len(near),len(stab)),dtype='i1')
        np.add.at(ct,(np.arange(len(near))[:,None],near),1)
        pred[a:z][valid]=ct.argmax(1)
        frac[a:z][valid]=ct.max(1)/25
    # Freeze names on discovery only. Keep ambiguous and QC cells unassigned.
    cols=[k+'.'+s for s in panels[k]]
    scores=S[cols].iloc[ref]
    means=scores.groupby(y).mean()
    effect=(means-scores.mean())/scores.std().clip(.1)
    stab['candidate']=effect.idxmax(axis=1)
    stab['specificity']=effect.max(axis=1)
    stab['panel_mean']=[means.loc[j,s] for j,s in enumerate(stab.candidate)]
    stab.loc[(stab.panel_mean<.25)|(stab.specificity<.25),'candidate']='unresolved'
    stab['source_count']=g.loc[ref].groupby(y,observed=True).source.nunique().values
    stab['supported_methods']=0
    for name in ['PCA','Harmony','scVI','MNN']:
        sub=stab.filter(regex='^'+name)
        if sub.shape[1] and not choice['embedding'].startswith(name):
            stab['supported_methods']+=(sub.max(1)>=.5).astype(int)
    stab['migration_mean']=S['States.Migration'].iloc[ref].groupby(y).mean()
    stab.to_csv(b/'evidence.tsv',sep='\t',index=False)
    name=stab.candidate.to_numpy()[pred]
    sc=S[cols].iloc[ix].to_numpy()
    second=np.sort(np.nan_to_num(sc,nan=-1),axis=1)[:,-2]
    top=np.nan_to_num(sc,nan=-1).argmax(1)
    supported=(np.array(cols)[top]==name)&(sc[np.arange(len(ix)),top]>=np.maximum(.35,second+.1))&(det[cols].iloc[ix].to_numpy()[np.arange(len(ix)),top]>=2)
    stable=((stab.J>=.75)&(stab.specificity>=.25)&(stab.source_count>=3)&(stab.supported_methods>=1)).values[pred]
    base=(pred>=0)&(frac>=.6)&~out.route_sensitive.values[ix]
    if k in ['CD4','CD8','NK']:
        base &= out.TNK_candidate.values[ix]==('TNK.'+k+('_T' if k!='NK' else ''))
    if k=='TNK':
        tcr=det['States.TCR'].values[ix]
        base &= np.where(np.isin(name,['TNK.NK','TNK.ILC_like']),tcr==0,tcr>=1)
    if k=='Fib':base &= (det['States.Fibroblast'].values[ix]>=2)&(det['States.Endothelium'].values[ix]<2)
    if k=='EC':base &= (det['States.Endothelium'].values[ix]>=2)&(det['States.Fibroblast'].values[ix]<2)
    if k=='DC':
        migrating=(pred>=0)&(frac>=.6)&(stab.migration_mean.values[pred]>=.8)&(stab.J.values[pred]>=.75)&(S['States.Migration'].values[ix]>=.6)&(det['States.Migration'].values[ix]>=2)&~out.route_sensitive.values[ix]
        out['DC_migration_supported']=False
        out.loc[ix,'DC_migration_supported']=migrating
        print('DC migration',migrating.sum(),g.source[migrating].nunique(),g.patient_id[migrating].nunique())
    vote=base&supported&stable&bool(choice['eligible'])
    reasons=np.select([pred<0,out.route_sensitive.values[ix],frac<.6,~base,~supported,~stable,
                      np.repeat(not choice['eligible'],len(ix))],
                      ['insufficient_data','route_change','weak_vote','lineage_conflict','panel_conflict',
                       'unstable_cluster','scale_failed'],'candidate')
    assert np.array_equal(vote,reasons=='candidate')
    out.loc[ix,k+'_reason']=reasons
    out[k+'_reason']=out[k+'_reason'].astype('category')
    lab=np.where(vote,name,'unresolved')
    out.loc[ix,k+'_candidate']=lab
    out[k+'_candidate']=out[k+'_candidate'].astype('category')
    np.savez(b/'transfer.npz',ix=ix,cluster=pred,share=frac,support=supported,stable=stable,pass_gate=vote)
    check=[]
    for split in ['patient','source']:
        test=(g.split.values==split)
        for cluster in range(len(stab)):
            tag=stab.candidate[cluster]
            m=test&(pred==cluster)&(frac>=.6)
            if not m.any():continue
            check.append([split,cluster,tag,m.sum(),g.source[m].nunique(),g.patient_id[m].nunique(),supported[m].mean(),vote[m].mean()])
    pd.DataFrame(check,columns=['split','cluster','candidate','n','sources','patients','panel_concordance','gate_fraction']).to_csv(b/'holdout.tsv',sep='\t',index=False)
    reports.append([k,len(ix),len(ref),len(stab),choice['eligible'],(pred<0).sum(),vote.sum(),len(set(lab)-{'unresolved'}),sum(vote&(g.split.values=='source')),sum(vote&(g.split.values=='patient'))])
    print(reports[-1],flush=True)
    pd.crosstab(g.l2_label,lab).to_csv(b/'transition.tsv',sep='\t')
summary=pd.DataFrame(reports,columns='branch population training clusters eligible rejected_projection candidates names source_hold patient_hold'.split())
summary.to_csv('summary.tsv',sep='\t',index=False)
for s in S.filter(regex='^States[.]'):
    out[s]=S[s]
assert out.row.is_unique and len(out)==2776289 and out.row.equals(df.row)
out.to_pickle('candidate_private.pkl')
print('PASS overlay')
