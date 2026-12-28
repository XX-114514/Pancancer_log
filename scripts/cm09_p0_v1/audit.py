from pathlib import Path
import pandas as pd, numpy as np, re, json
C=Path('../20261225_ici_atlas_v2_L4_niche_v1/cache')
U=pd.read_csv(C/'unit_cache_meta_private.tsv.gz',sep='\t',dtype=str,keep_default_na=False)
valid=U.phase_harmonised.isin(['pre','post'])
for k in ['is_tumour','is_true_ici','patient_verified','timepoint_verified']:
    assert set(U[k].str.lower())<=set('true false 1 0'.split()),k
    valid &= U[k].str.lower().isin(['true','1'])
assert U.unit_id.is_unique and not valid.any()
def norm(s):
    return re.sub('[^A-Z0-9]','',s.upper())
def tokens(s):
    return {norm(s)}|set(re.findall('(?:GSE|EGAS|PRJNA|SRP|E-MTAB-?)\\d+',s.upper()))
def ids(df,col):
    a=set()
    for src,key in zip(df.source,df[col]):
        v=norm(key)
        for t in sorted(tokens(src),key=len,reverse=True):
            if v.startswith(t): v=v[len(t):];break
        if v not in ('','NA','NAN','NULL','NONE','UNKNOWN','UNK','NOTAVAILABLE'): a.add(v)
    return a
A=pd.read_csv(Path.home()/'01.xiongxin/atlas31_v14_downstream_20261222/units_private.tsv',sep='\t',dtype=str,keep_default_na=False)
shared={s for s in U.source.unique() if any(tokens(s)&tokens(t) for t in A.source.unique())}
if __name__=='__main__':
    print(sorted(A.source.unique()),sorted(U.source.unique()),shared)
    print(U.groupby(['is_true_ici','treatment_arm']).size())
    rows=[]
    for name,b in [('cache',U),('eligible',U[valid])]:
        z=b[b.source.isin(shared)]
        rows.append(dict(scope=name,atlas_sources=A.source.nunique(),atlas_patients=A.patient.nunique(),ici_sources=b.source.nunique(),ici_patients=b.pat_uid.nunique(),shared_sources=z.source.nunique(),quarantine_patients=z.pat_uid.nunique(),raw_matches=len((set(A.patient)&set(b.patient_key))-{'','NA','nan','unknown'}),normalized_collisions=len(ids(A,'patient')&ids(b,'patient_key')),within_source_candidates=sum(len(ids(g,'patient_key')&ids(A[A.source.map(lambda t:bool(tokens(t)&tokens(s)))],'patient')) for s,g in z.groupby('source'))))
    print(rows)
    pd.DataFrame(rows).to_csv('audit.tsv',sep='\t',index=False)
V=pd.read_csv('../20261223_ici_atlas_v2_p0_p2_recheck_v1/p0_1_clinical_v2/unit_clinical_master_v2_private.tsv.gz',sep='\t',dtype=str,index_col=0,keep_default_na=False)
assert V.index.is_unique
valid=U.phase_harmonised.isin(['pre','post']) & (V.phase_harmonised.reindex(U.unit_id).values==U.phase_harmonised.values)
for k in ['is_tumour','is_true_ici','patient_verified']:
    valid &= U[k].str.lower().isin(['true','1'])
assert valid.any()
if __name__=='__main__':
    f=pd.read_csv(Path.home()/'01.xiongxin/atlas31_v14_downstream_20261222/cluster/measured.tsv',sep='\t',index_col=0)
    a=A.set_index('unit').loc[f.index]
    print('matched units',len(a),a.source.nunique(),len(U[valid]))
    def tail(s):
        return {norm(re.split(r':+|[|/]',x)[-1]) for x in s}-{'','UNKNOWN','NA','NONE','NAN'}
    out=[]
    for label,b in [('cache',U),('A1',U[valid])]:
        for src,g in b.groupby('source'):
            t=a[a.source==src]
            out.append([label,src,len(t),t.patient.nunique(),len(g),g.pat_uid.nunique(),len(ids(t,'patient')&ids(g,'patient_key')),len(tail(t.patient)&tail(g.patient_key))])
            if src in shared:
                print(src,[re.sub('[a-zA-Z]','X',re.sub('[0-9]','0',s.iloc[0])) if len(s) else '-' for s in [t.patient,g.patient_key]])
    y=pd.DataFrame(out,columns='scope source atlas_units atlas_people ici_units ici_people stripped tail'.split())
    y.to_csv('sources.tsv',sep='\t',index=False)
    print(y[y.source.isin(shared)],y.groupby('scope').sum(numeric_only=True))
    print(U[U.source.isin(shared)].groupby(['source','phase_harmonised','is_true_ici']).size())
    for src in sorted(shared):
        x=a[a.source==src].patient
        z=U[U.source==src].patient_key
        def keys(s):
            return {re.sub(r'^0+','',re.findall(r'\d+',v)[-1]) for v in tail(s) if re.findall(r'\d+',v)}
        print(src,'numeric collision only',len(keys(x)&keys(z)),len(keys(x)),len(keys(z)))
