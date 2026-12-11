import sys; from common import *; from scipy.sparse.csgraph import connected_components; from scipy.spatial import cKDTree
W2=f'{X}/spatial_xenium/analysis/malignant_programs_x_modules_v1'; coh=[c for c in DISC if c!='GSE311609'][int(sys.argv[1])]
FAM={'Lymphoid':['SM02','SM03','SM07'],'Vascular':['SM04','SM09','SM10']}; rng=np.random.default_rng(20261211)
N=pd.read_csv(f'{W}/match/niches.tsv',sep='\t').query('cohort==@coh'); z=np.load(f'{W}/niche/{coh}/cell_niche.npz'); secs=list(z['secs'])
sh=gene_sets(coh); used=np.array([g.strip() for g in open(f'{S0}/reference/ref_genes.txt') if g.strip() in sh]); mp=[l.rstrip('\n').split('\t') for l in open(f'{W2}/code/gavish2023_cancer_MPs.tsv')][1:]; m6=np.isin(used,[g for p,g in mp if p.startswith('MP6 ')])
def pieces(xy,gap=150):
    b=np.floor(xy/(gap/3)).astype(int); u,inv=np.unique(b,axis=0,return_inverse=True); inv=inv.ravel(); p=cKDTree(u).query_pairs(3,output_type='ndarray')
    n,l=connected_components(sp.coo_matrix((np.ones(len(p)),(p[:,0],p[:,1])),shape=(len(u),len(u))),directed=False); l=l[inv]; c=np.bincount(l); return l,c
PI=CLS.index('Parenchyma'); R={}; tot=np.zeros(len(used)); ntot=0; info=[]
def add(var,t,u,M,idx,near,far,strat):
    for b in np.unique(strat):
        a,f=idx[near&(strat==b)],idx[far&(strat==b)]
        if len(a)<50 or len(f)<50: continue
        A=np.asarray(M[a].sum(0)).ravel(); F=np.asarray(M[f].sum(0)).ravel()
        for v,A_ in ((var,A),)+(((var.replace('shuf','plant'),np.where(m6,rng.binomial(A.astype(int),.7),A)),) if var=='shuf' else ()):
            l=np.log2((A_/A_.sum()*1e6+5)/(F/F.sum()*1e6+5)); w=len(a)*len(f)/(len(a)+len(f)); k=R.setdefault((v,t,u),[0,0.]); k[0]=k[0]+w*l; k[1]+=w
for s,u,M,g,xy,au in sections(coh):
    if s not in secs: continue
    f=np.load(f'{W}/annot/{coh}/{s}.npz'); lab=f['lab']; assert len(lab)==M.shape[0] and np.allclose(f['xy'],xy,atol=.01)
    M=M[:,pd.Index(g).get_indexer(used)].tocsr(); q=z['sec']==secs.index(s); nic=np.full(len(lab),-1); nic[z['cell'][q]]=z['niche'][q]
    P=np.where((lab==PI)&(nic>=0))[0]; O=np.where((lab>=0)&(lab!=PI))[0]
    if len(P)<200 or len(O)<50: continue
    tot+=np.asarray(M[P].sum(0)).ravel(); ntot+=len(P); tr=cKDTree(xy[O]); ok=tr.query(xy[P])[0]>=15
    pc=pieces(xy)[0][P]
    nO=tr.query_ball_point(xy[P],50,return_length=True); nP=cKDTree(xy[lab==PI]).query_ball_point(xy[P],50,return_length=True); st=np.digitize(nP/(nP+nO),[.5,.7,.85])
    for t,ms in FAM.items():
        T=np.where(np.isin(nic,N[N.module.isin(ms)].niche)&(lab!=PI)&(lab>=0))[0]
        if len(T)<50: continue
        d=cKDTree(xy[T]).query(xy[P])[0]; near=ok&(d<=100); far=ok&(d>200); info.append((s,u,t,len(T),near.sum(),far.sum()))
        add('main',t,u,M,P,near,far,st); add('piece',t,u,M,P,near,far,pc*4+st)
    print(s,info[-1] if info else '',flush=True)
K=list(R); np.savez_compressed(f'{W2}/out_piece/{coh}.npz',L=np.array([R[k][0]/R[k][1] for k in K]).reshape(len(K),len(used)),var=[k[0] for k in K],target=[k[1] for k in K],unit=[str(k[2]) for k in K],genes=used.astype(str),mean=tot/max(ntot,1)); pd.DataFrame(info,columns=['section','unit','target','n_target','near','far']).to_csv(f'{W2}/out_piece/{coh}_cells.tsv',sep='\t',index=False); print('DONE',len(K))
