from common import *; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
W2=f'{X}/spatial_xenium/analysis/malignant_programs_x_modules_v1'; DV=LinearSegmentedColormap.from_list('d',['#257de0','#efefef','#ec4647'])
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','text.color':'#222','axes.labelcolor':'#222','axes.spines.top':False,'axes.spines.right':False})
D=pd.read_csv(f'{W2}/out/program_by_cohort.tsv',sep='\t'); D.program=D.program.str.replace(r'\s+',' ',regex=True); D=D[D.n_units>=3]; m=D[D['var']=='main']
pr=m.groupby('program').cancer.nunique(); pr=sorted(pr[pr>=3].index,key=lambda p:int(p.split()[0][2:]))
lab=lambda c:f'{C[c][0]} · {c}'
f,ax=plt.subplots(1,2,figsize=(15,9.5),sharey=True,gridspec_kw=dict(width_ratios=[10,9],wspace=.03))
for x,t in zip(ax,['Lymphoid','Vascular']):
    q=m[m.target==t]; cs=sorted(q.cohort.unique(),key=lambda c:(C[c][0],c)); a=q.pivot(index='program',columns='cohort',values='med').reindex(pr)[cs]; s=q.pivot(index='program',columns='cohort',values='sup').reindex(pr)[cs]
    im=x.imshow(np.ma.masked_invalid(a.values.astype(float)),cmap=DV,vmin=-.6,vmax=.6,aspect='auto'); x.set_xticks(range(len(cs)),[lab(c) for c in cs],rotation=50,ha='right'); x.set_yticks(range(len(pr)),pr); x.set_title(f'Near vs far from {t.lower()} modules',loc='left')
    for i in range(len(pr)):
        for j in range(len(cs)):
            if s.values[i,j]==True: x.text(j,i,'●',ha='center',va='center',fontsize=9)
            elif pd.isna(a.values[i,j]): x.text(j,i,'–',ha='center',va='center',color='#bbb')
    x.tick_params(length=0); [k.set_visible(False) for k in x.spines.values()]; x.set_xticks(np.arange(-.5,len(cs)),minor=True); x.set_yticks(np.arange(-.5,len(pr)),minor=True); x.grid(which='minor',color='white',lw=2); x.tick_params(which='minor',length=0)
f.colorbar(im,ax=ax,fraction=.02,pad=.01,label='Programme score, near minus far (log2, median unit)')
f.suptitle('Tumour-cell programmes near spatial modules.   ● = passes all four cohort criteria   – = fewer than 5 usable genes or no data',x=.12,y=.93,ha='left',fontsize=10)
f.savefig(f'{W2}/figures/fig1_program_heatmap.png',dpi=180,bbox_inches='tight')
H=pd.read_csv(f'{W2}/out_posthoc/program_by_cohort.tsv',sep='\t'); H=H[H.program.str.startswith('MP6 ')&(H.n_units>=3)]
V=[('Main analysis',m[m.program.str.startswith('MP6 ')&(m.target=='Lymphoid')],'#257de0'),('Matched on distance to endothelium',H[H['var']=='ecmatch'],'#f2a600'),('Only cells >50 µm from endothelium',H[H['var']=='ecfar'],'#00b894'),('Shuffled near/far (negative control)',D[(D['var']=='shuf')&(D.target=='Lymphoid')&D.program.str.startswith('MP6 ')],'#999999')]
cs=sorted(V[0][1].cohort.unique(),key=lambda c:(C[c][0],c)); f,x=plt.subplots(figsize=(9,5.6))
for k,(n,d,c) in enumerate(V):
    d=d.set_index('cohort').reindex(cs); y=np.arange(len(cs))+(k-1.5)*.17; s=d['sup'].eq(True).values
    x.scatter(d.med[s],y[s],s=52,c=c,zorder=3); x.scatter(d.med[~s],y[~s],s=46,facecolors='white',edgecolors=c,lw=1.8,zorder=3); x.scatter([],[],s=50,c=c,label=n)
x.scatter([],[],s=46,facecolors='white',edgecolors='#555',lw=1.8,label='Open: does not pass cohort criteria'); x.axvline(0,color='#888',lw=1); x.set_yticks(range(len(cs)),[lab(c) for c in cs]); x.invert_yaxis(); x.grid(axis='x',color='#eee'); x.set_axisbelow(True); x.spines['left'].set_visible(False); x.tick_params(length=0)
x.set_xlabel('Hypoxia programme (MP6), near minus far from lymphoid modules (log2, median unit)'); x.legend(frameon=False,bbox_to_anchor=(1.01,1),loc='upper left',fontsize=8.5); x.set_title('Is lower hypoxia near lymphoid modules just proximity to vessels?',loc='left')
f.savefig(f'{W2}/figures/fig2_hypoxia_lymphoid.png',dpi=180,bbox_inches='tight')
