from common import *; import json
pd.set_option('display.width',250); r=[]
for c in COH:
    j=json.load(open(f'{W}/annot/{c}/receipt.json')); s=pd.read_csv(f'{W}/annot/{c}/sections.tsv',sep='\t'); g=pd.read_csv(f'{W}/annot/{c}/gate.tsv',sep='\t'); f=s[CLS].sum()/s[CLS].sum().sum()
    r.append(dict(cohort=c,nsec=len(s),cells=s.n.sum(),pred=round(s.predicted.sum()/s.n.sum(),2),dep=s.med_depth.median(),p50=round(np.average(s.frac_p50.fillna(0),weights=s.predicted),2),genes=j['genes'],fail=','.join(g.cls[~g.passes]),markbad=','.join(k for k,v in j['marker_ok'].items() if not v),q=j['qualified'],**f.round(2).rename(lambda x:x[:5]).to_dict()))
D=pd.DataFrame(r); D.to_csv(f'{W}/annot/QC_summary.tsv',sep='\t',index=False); print(D.to_string())
for c in('GSE343070','GSE348499'):
    a=pd.read_csv(f'{W}/annot/{c}/author_vs_pred.tsv',sep='\t'); t=a.pivot_table(index='author',columns='pred',values='n',aggfunc='sum').fillna(0); print(c,'\n',t.div(t.sum(1),axis=0).round(2).assign(n=t.sum(1)).to_string())
