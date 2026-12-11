import sys,json; from common import *
from sklearn.linear_model import SGDClassifier
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import MaxAbsScaler
coh=COH[int(sys.argv[1])]; th=int(sys.argv[2]); grp,canc,role,_=C[coh]; out=f'{W}/annot/{coh}'; os.makedirs(out,exist_ok=True); rng=np.random.default_rng(20261211)
shared=gene_sets(coh); rg=np.array([x.strip() for x in open(f'{S0}/reference/ref_genes.txt')]); used=np.array([x for x in rg if x in shared]); mintx=20 if len(shared)<1000 else 40
print(coh,'panel',len(shared),'used',len(used),flush=True)
# pass 1: counts on used genes + depth on shared panel genes
S=[]; sh=np.array(sorted(shared))
for s,u,M,g,xy,au in sections(coh):
    ix=pd.Index(g); S.append(dict(s=s,u=u,M=M[:,ix.get_indexer(used)].astype(np.float32).tocsr(),d=np.asarray(M[:,ix.get_indexer(sh)].sum(1)).ravel(),xy=xy,au=au)); del M
pool=np.concatenate([rng.choice(x['d'][x['d']>=mintx],20000) for x in S if (x['d']>=mintx).sum()>=200])
R=sp.load_npz(f'{S0}/reference/ref_counts.npz').tocsr(); o=pd.read_csv(f'{S0}/reference/ref_obs.tsv.gz',sep='\t',keep_default_na=False)
cc=o.cancer.str.replace(' ','_'); mal=(o.label=='Malignant').values
if canc is None: km=np.zeros(len(o),bool); km[rng.choice(np.where(mal)[0],10000,replace=False)]=True
else: km=mal&cc.isin(canc).values
assert km.sum()>0
keep=(~mal)|km; R=R[keep][:,pd.Index(rg).get_indexer(used)].astype(np.int64); o=o[keep]
t=np.asarray(R.sum(1)).ravel(); p=np.minimum(1,rng.choice(pool,R.shape[0])/np.maximum(t,1)); Y=R.copy(); Y.data=rng.binomial(R.data,np.repeat(p,np.diff(R.indptr))); Y.eliminate_zeros()
ok=np.asarray(Y.sum(1)).ravel()>=mintx; Z=norm(Y[ok]); y=o.label.map(coarse).values[ok].astype(object); src=o.source.values[ok]
mg=lambda l: 'Parenchyma' if l in('Malignant','Epithelial_nonmalignant','Melanocytic_nonmalignant') else l
def fit(a,b):
    sc=MaxAbsScaler().fit(a); return sc,SGDClassifier(loss='log_loss',alpha=1e-4,class_weight='balanced',max_iter=30,tol=None,random_state=20261208,n_jobs=th).fit(sc.transform(a),b)
def pred(sc,cl,a):
    pr=cl.predict_proba(sc.transform(a)); Q=np.zeros((a.shape[0],len(CLS)),np.float32)
    for j,c in enumerate(cl.classes_): Q[:,CLS.index(mg(c))]+=pr[:,j]
    return Q
ym=np.array([mg(v) for v in y]); cv=np.empty(len(y),object)
for a,b in GroupKFold(5).split(Z,y,src): cv[b]=np.array(CLS,object)[pred(*fit(Z[a],y[a]),Z[b]).argmax(1)]
rows=[dict(cohort=coh,role=role,cls=c,n=int((ym==c).sum()),recall=float((cv[ym==c]==c).mean()),precision=float((ym[cv==c]==c).mean()) if (cv==c).any() else 0) for c in CLS]
G=pd.DataFrame(rows); G['passes']=(G.recall>=.6)&(G.precision>=.6); G.to_csv(f'{out}/gate.tsv',sep='\t',index=False); pd.crosstab(ym,cv).to_csv(f'{out}/gate_confusion.tsv',sep='\t'); print(G.to_string(),flush=True)
sc,cl=fit(Z,y)
MK={'Parenchyma':['EPCAM','CDH1','KRT7','KRT5','KRT18','MLANA','PMEL','SOX10','INSM1','CHGA','ASCL1','CA9'],'T_NK':['CD3E','CD3D','CD2','CD3G','TRAC'],'B_Plasma':['MS4A1','CD79A','CD19','MZB1','TNFRSF17'],'Myeloid':['CD68','CD163','CD14','CSF1R','MS4A7'],'Endothelial':['PECAM1','VWF','CDH5','CLDN5'],'Fibroblast':['PDGFRA','DCN','LUM','FBLN1','COL5A2']}
grpof={**{c:c for c in CLS},'CD4T':'T_NK','CD8T':'T_NK','NK_ILC':'T_NK','B':'B_Plasma','Plasma':'B_Plasma','Mono_Mac':'Myeloid','DC':'Myeloid','Mast':'Myeloid','Neutrophil':'Myeloid'}
mk=pd.DataFrame(0.,index=sorted(set(grpof.values())),columns=[g for v in MK.values() for g in v if g in used]); nk=pd.Series(0.,index=mk.index); reg=[]; conf=[]
for x in S:
    g=np.where(x['d']>=mintx)[0]; lab=np.full(len(x['d']),-1,np.int8); pb=np.zeros(len(lab),np.float16)
    for i in range(0,len(g),100000):
        k=g[i:i+100000]; N=norm(x['M'][k]); Q=pred(sc,cl,N); lab[k]=Q.argmax(1); pb[k]=Q.max(1)
        gg=np.array([grpof[CLS[j]] for j in lab[k]])
        sub=N[:,[list(used).index(m) for m in mk.columns]].toarray()
        for q in np.unique(gg): mk.loc[q]+=sub[gg==q].sum(0); nk[q]+=(gg==q).sum()
    np.savez_compressed(f"{out}/{x['s']}.npz",xy=x['xy'].astype(np.float32),lab=lab,prob=pb,depth=x['d'].astype(np.int32),unit=x['u'])
    fr=np.bincount(lab[lab>=0],minlength=len(CLS)); reg.append(dict(cohort=coh,section=x['s'],unit=x['u'],n=len(lab),predicted=int((lab>=0).sum()),med_depth=float(np.median(x['d'])),frac_p50=float((pb[lab>=0]>=.5).mean()) if (lab>=0).any() else np.nan,**dict(zip(CLS,fr))))
    if x['au'] is not None and (lab>=0).any(): conf.append(pd.crosstab(x['au'][lab>=0],np.array(CLS)[lab[lab>=0]]).stack().rename('n').reset_index().set_axis(['author','pred','n'],axis=1).assign(unit=x['u']))
pd.DataFrame(reg).to_csv(f'{out}/sections.tsv',sep='\t',index=False); (mk.div(nk.clip(lower=1),axis=0)).assign(n=nk).to_csv(f'{out}/marker_means.tsv',sep='\t')
if conf: pd.concat(conf).to_csv(f'{out}/author_vs_pred.tsv',sep='\t',index=False)
mm=mk.div(nk.clip(lower=1),axis=0); q={k:bool(mm[[m for m in v if m in mm]].div(mm[[m for m in v if m in mm]].max().clip(lower=1e-9)).mean(1).idxmax()==k) for k,v in MK.items() if any(m in mm for m in v)}
json.dump(dict(cohort=coh,genes=len(used),panel=len(shared),mintx=mintx,ref=int(ok.sum()),mal_ref=int((y=='Malignant').sum()),surrogate_malignant=canc is None,marker_ok=q,qualified=sum(q.values())>=5),open(f'{out}/receipt.json','w'),indent=1); print('DONE',q,flush=True)
