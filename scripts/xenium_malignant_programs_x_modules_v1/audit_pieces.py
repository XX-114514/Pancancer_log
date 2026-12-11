import sys; sys.path.insert(0,'.')
from common import *; from scipy.spatial import cKDTree; from scipy.sparse.csgraph import connected_components
FAM={'Lymphoid':['SM02','SM03','SM07'],'Vascular':['SM04','SM09','SM10']}; PI=CLS.index('Parenchyma'); rows=[]
A=pd.read_csv(f'{W}/match/niches.tsv',sep='\t')
def pieces(xy,gap=150):
    b=np.floor(xy/(gap/3)).astype(int); u,inv=np.unique(b,axis=0,return_inverse=True); inv=inv.ravel(); p=cKDTree(u).query_pairs(3,output_type='ndarray')
    n,l=connected_components(sp.coo_matrix((np.ones(len(p)),(p[:,0],p[:,1])),shape=(len(u),len(u))),directed=False); l=l[inv]; c=np.bincount(l); return l,c
for coh in [c for c in DISC if c!='GSE311609']:
    N=A[A.cohort==coh]; z=np.load(f'{W}/niche/{coh}/cell_niche.npz')
    for si,s in enumerate(z['secs']):
        f=np.load(f'{W}/annot/{coh}/{s}.npz'); lab=f['lab']; xy=f['xy'].astype(float); q=z['sec']==si; nic=np.full(len(lab),-1); nic[z['cell'][q]]=z['niche'][q]
        l,c=pieces(xy); P=np.where((lab==PI)&(nic>=0))[0]; O=np.where((lab>=0)&(lab!=PI))[0]
        if len(P)<200 or len(O)<50: continue
        ok=cKDTree(xy[O]).query(xy[P])[0]>=15
        for t,ms in FAM.items():
            T=np.where(np.isin(nic,N[N.module.isin(ms)].niche)&(lab!=PI)&(lab>=0))[0]
            if len(T)<50: continue
            d=cKDTree(xy[T]).query(xy[P])[0]; near=ok&(d<=100); far=ok&(d>200); hasT=np.isin(l[P],np.unique(l[T])); big=(c>=500).sum()
            hn=np.isin(l[P],np.unique(l[P][near])); rows.append((coh,s,str(f['unit']),t,int(big),near.sum(),far.sum(),float((far&~hn).sum()/max(far.sum(),1))))
    print(coh,flush=True)
R=pd.DataFrame(rows,columns='cohort section unit target pieces500 near far far_in_piece_without_near'.split()); R.to_csv(f'{X}/spatial_xenium/analysis/malignant_programs_x_modules_v1/audit/pieces.tsv',sep='\t',index=False)
print(R.groupby(['cohort','target']).apply(lambda x:pd.Series(dict(sections=len(x),pieces_med=x.pieces500.median(),pieces_max=x.pieces500.max(),far=x.far.sum(),frac_far_no_near_piece=(x.far_in_piece_without_near*x.far).sum()/x.far.sum()))).to_string())
