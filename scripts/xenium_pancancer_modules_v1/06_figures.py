from common import *; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'text.color':'#222','axes.labelcolor':'#222'})
DV=LinearSegmentedColormap.from_list('d',['#257de0','#efefef','#ec4647']); SQ=LinearSegmentedColormap.from_list('s',['#cce3fd','#338ced','#0e3d7e'])
M=pd.read_csv(f'{W}/match/modules.tsv',sep='\t'); M=M[M.pancancer]; N=pd.read_csv(f'{W}/match/niches.tsv',sep='\t')
FAM={'SM01':'Tumour core','SM02':'Lymphoid','SM03':'Lymphoid','SM07':'Lymphoid','SM04':'Vascular','SM10':'Vascular','SM09':'Vascular','SM05':'Neutrophil','SM06':'Macrophage','SM08':'Plasma-stroma'}
od=list(FAM); M=M.set_index('module').loc[od]; lab=[f'{m}  {FAM[m]}' for m in od]
cl=['Parenchyma','B','CD4T','CD8T','NK_ILC','DC','Plasma','Mono_Mac','Neutrophil','Mast','Fibroblast','Endothelial','Mural']
pv=pd.read_csv(f'{W}/match/prevalence.tsv',sep='\t'); cs=DISC.copy(); cs.remove('GSE311609'); cs=sorted(cs,key=lambda c:(C[c][0],c)); pv=pv.pivot(index='module',columns='cohort',values='median_frac').loc[od,cs]
f,ax=plt.subplots(1,2,figsize=(14,5.2),gridspec_kw=dict(width_ratios=[1.15,1],wspace=.06))
a=M[['e_'+c for c in cl]].values; im=ax[0].imshow(a,cmap=DV,vmin=-3,vmax=3,aspect='auto'); ax[0].set_xticks(range(len(cl)),[c.replace('_','/') for c in cl],rotation=45,ha='right'); ax[0].set_yticks(range(len(od)),lab); ax[0].set_title('Cell-class enrichment vs cohort average (log2)',loc='left')
for i in range(a.shape[0]):
    for j in range(a.shape[1]):
        if abs(a[i,j])>=1: ax[0].text(j,i,f'{a[i,j]:.1f}',ha='center',va='center',fontsize=7,color='white' if abs(a[i,j])>2.2 else '#222')
f.colorbar(im,ax=ax[0],fraction=.03,pad=.01)
b=pv.values*100; im=ax[1].imshow(np.ma.masked_invalid(np.log10(b+.1)),cmap=SQ,vmin=-.5,vmax=1.9,aspect='auto'); ax[1].set_xticks(range(len(cs)),[f'{C[c][0]}\n{c}' for c in cs],rotation=60,ha='right',fontsize=7.5); ax[1].set_yticks([]); ax[1].set_title('Share of cells in the module, median unit (%)',loc='left')
for i in range(b.shape[0]):
    for j in range(b.shape[1]):
        if np.isfinite(b[i,j]): ax[1].text(j,i,f'{b[i,j]:.0f}' if b[i,j]>=10 else f'{b[i,j]:.1f}',ha='center',va='center',fontsize=7.5,color='white' if b[i,j]>8 else '#222')
        else: ax[1].text(j,i,'–',ha='center',va='center',color='#999')
for x in ax: x.tick_params(length=0); [s.set_visible(False) for s in x.spines.values()]; x.set_xticks(np.arange(-.5,len(x.get_xticks())),minor=True); x.set_yticks(np.arange(-.5,len(od)),minor=True); x.grid(which='minor',color='white',lw=2); x.tick_params(which='minor',length=0)
f.savefig(f'{W}/figures/fig1_modules.png',dpi=200,bbox_inches='tight')
T=pd.read_csv(f'{W}/match/pairs_summary.tsv',sep='\t'); n=len(cl); m=np.full((n,n),np.nan); tx={}
for r in T.itertuples():
    i,j=sorted((cl.index(r.a),cl.index(r.b)),reverse=True); m[i,j]=r.med_ring; tx[i,j]=r.near if r.near>=3 else (-r.apart if r.apart>=3 else 0)
f,x=plt.subplots(figsize=(8.5,7)); im=x.imshow(m,cmap=DV,vmin=-.6,vmax=.6); x.set_xticks(range(n-1),[c.replace('_','/') for c in cl[:-1]],rotation=45,ha='right'); x.set_yticks(range(1,n),[c.replace('_','/') for c in cl[1:]]); x.set_xlim(-.5,n-1.5); x.set_ylim(n-.5,.5)
for (i,j),t in tx.items():
    if t: x.text(j,i,str(abs(t)),ha='center',va='center',fontsize=8)
for s in x.spines.values(): s.set_visible(False)
x.tick_params(length=0); f.colorbar(im,fraction=.04,label='log2 observed/expected, 15–50 µm'); x.set_title('Cell-class neighbours beyond the local 200 µm composition\nred = near, blue = apart; number = cancers (of 7) that agree, shown if ≥3',loc='left',fontsize=10)
f.savefig(f'{W}/figures/fig2_pairs.png',dpi=200,bbox_inches='tight')
COL={'Lymphoid':'#257de0','Vascular':'#f2a600','Plasma-stroma':'#00b894','Myeloid':'#ec4647','Tumour core':'#d9d9d9'}; FAM={k:('Myeloid' if v in('Neutrophil','Macrophage') else v) for k,v in FAM.items()}
f,ax=plt.subplots(2,3,figsize=(15,10)); h=N.set_index(['cohort','niche']).module
for x,c in zip(ax.flat,['GSE347080','GSE343070','GSE316387','GSE332850','GSE350571','S-BIAD4387']):
    z=np.load(f'{W}/niche/{c}/cell_niche.npz'); fam=np.array([FAM.get(h.get((c,k)),'') for k in range(int(z['niche'].max())+1)])[z['niche']]
    s=np.argmax([(fam[z['sec']==k]=='Lymphoid').mean() for k in range(len(z['secs']))]); q=z['sec']==s; xy=np.load(f"{W}/annot/{c}/{z['secs'][s]}.npz")['xy'][z['cell'][q]]/1000; fq=fam[q]
    x.scatter(*xy[fq==''].T,s=.15,c='#eeeeee',lw=0,rasterized=True)
    for k in COL: x.scatter(*xy[fq==k].T,s=.15 if k=='Tumour core' else .6,c=COL[k],lw=0,rasterized=True)
    x.set_aspect('equal'); x.invert_yaxis(); x.set_title(f"{C[c][0]} · {c}",loc='left',fontsize=9); x.tick_params(labelsize=7)
f.legend(handles=[plt.Line2D([],[],marker='o',ls='',color=v,label=k,ms=8) for k,v in COL.items()]+[plt.Line2D([],[],marker='o',ls='',color='#eee',mec='#bbb',label='Other niche (palest)',ms=8)],loc='lower center',ncol=6,frameon=False); f.suptitle('Module families in tissue: the most lymphoid-rich section of each cohort (axes in mm)',x=.12,ha='left'); f.savefig(f'{W}/figures/fig3_maps.png',dpi=170,bbox_inches='tight')
