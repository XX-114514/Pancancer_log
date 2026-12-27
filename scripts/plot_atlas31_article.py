"""Reproduce article panels from archived public data. Run at repository root."""
import csv
import shutil
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap as Palette
from matplotlib.patches import Patch
from scipy.cluster.hierarchy import dendrogram, linkage
import numpy as np

out = Path('assets/publication/atlas31_article')
out.mkdir(exist_ok=True, parents=True)
mpl.rcParams.update({'font.family':'Liberation Sans','font.size':8,'axes.titlesize':9,
    'axes.labelsize':8,'axes.linewidth':.6,'axes.spines.top':False,'axes.spines.right':False,
    'xtick.major.size':2.5,'ytick.major.size':2.5,'xtick.major.width':.6,'ytick.major.width':.6,
    'legend.frameon':False,'legend.fontsize':7.5,'svg.fonttype':'none',
    'svg.hashsalt':'atlas31','text.color':'#22252b','axes.labelcolor':'#22252b'})
blue,red,teal,purple,amber,grey='#3C5488','#CE503D','#008D80','#8462A8','#E8A344','#717B89'
pale='#edf1f5'
div=Palette.from_list('effect',['#284c8e','#79add3','#faf9f6','#eea07d','#b22f40'])
seq=Palette.from_list('similarity',['#faf9f5','#a4d8ce','#32998e','#004846'])
mods=[f'CM{i:02d}' for i in range(1,14)]
def read(pattern):
    p,=Path('.').glob(pattern)
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def track(t,g):
    return read('runs/snapshots/20261227_rerun_track'+t+'*/'+g)
def canvas(height):
    return plt.figure(figsize=(7.2,height))
def panel(f,l,x,y,title=''):
    f.text(x,y,l,fontsize=12,fontweight='bold',va='center')
    if title:f.text(x+.032,y,title,fontsize=9,fontweight='bold',va='center')
def save(f,n):
    f.savefig(out/f'fig{n}.png',dpi=360,facecolor='white')
    f.savefig(out/f'fig{n}.svg',metadata={'Date':None})
    svg=out/f'fig{n}.svg'
    svg.write_text('\n'.join(line.rstrip() for line in svg.read_text().splitlines())+'\n')
    plt.close(f)
def heat(a,z,cols,rows,cmap,lo,hi,rot=55):
    z=np.array(z)
    im=a.pcolormesh(z,cmap=cmap,vmin=lo,vmax=hi,edgecolors='white',lw=.4)
    a.set_ylim(len(z),0)
    a.set_xticks(np.arange(len(cols))+.5,cols,rotation=rot,ha='right',rotation_mode='anchor')
    a.set_yticks(np.arange(len(rows))+.5,rows)
    a.tick_params(length=0,pad=2)
    for s in a.spines.values():s.set_visible(False)
    return im
def key(f,im,xy,ticks,title):
    c=f.colorbar(im,cax=f.add_axes(xy),orientation='horizontal',ticks=ticks)
    c.outline.set_visible(False)
    c.ax.tick_params(labelsize=7,pad=1,length=2)
    c.ax.set_title(title,fontsize=8,pad=3)
def strip(a,labels):
    y=np.arange(len(labels))
    a.set(ylim=(len(y)-.5,-.5),yticks=y,yticklabels=labels)
    for i in y[::2]:a.axhspan(i-.5,i+.5,color='#f3f5f8',lw=0,zorder=-2)
    a.tick_params(axis='y',length=0)
    a.spines['left'].set_visible(False)
    return y
def ci(a,y,x,low,high,c,marker='o',size=4):
    a.plot([low,high],[y,y],color=c,lw=.9)
    a.plot(x,y,marker,ms=size,color=c,mew=.35,mec='white')
def legend(f,colors,labels,x,y,n):
    f.legend([Patch(fc=c) for c in colors],labels,loc='upper left',bbox_to_anchor=(x,y),
             ncol=n,handlelength=1,handletextpad=.4,columnspacing=1,borderaxespad=0)
# Original published composite. No digitisation or reconstruction of cell coordinates.
shutil.copyfile('assets/publication/20261227_progress/P1_atlas31_v14_overview.png',out/'fig1.png')
# Disjoint Atlas31 routes. The Annotation 1 calls below are specific to Tissue.
l4=read('releases/atlas31_L4_v1.4/atlas31_L4_v1.4.tsv')
total=sum(int(r['cells']) for r in l4)
eligible=sum(int(r['cells']) for r in l4 if r['l4_main_analysis']=='1')
record=Path('runs/20261219_atlas31_l2_fine_v1.md').read_text()
tissue=[855360,204377,48858,189857]
assert all(f'{v:,}' in record for v in tissue)
assert sum(tissue)==1298452 and (total,eligible)==(2375295,2333627)
combined=total+tissue[0]
f=canvas(2.45)
for i,(title,names,values,colors) in enumerate([
    ('Reference composition',['L4 microenvironment','Malignant'],[total,tissue[0]],[blue,red]),
    ('Tissue route · Annotation 1',['Malignant','Uncertain','Non-malignant','Unmatched'],tissue,[red,amber,teal,grey])]):
    x=.025+.50*i
    f.text(x,.89,title,weight='bold',fontsize=10)
    f.text(x,.75,f'{sum(values):,} cells',fontsize=13)
    ax=f.add_axes([x,.58,.435,.10])
    left=0
    for j,(name,n,c) in enumerate(zip(names,values,colors)):
        ax.barh(0,n,left=left,color=c,edgecolor='white',height=1)
        left+=n
        y=.46-.119*j
        f.text(x,y,'■',color=c,fontsize=10)
        f.text(x+.025,y,name)
        f.text(x+.34,y,f'{n:,}',ha='right')
        f.text(x+.431,y,f'{n/sum(values):.1%}',ha='right')
    ax.set(xlim=(0,left),ylim=(-.5,.5))
    ax.axis('off')
save(f,'1b')

# 2. Aligned programme and signature matrices. Clustering controls visual order only.
d=track('C','c1_malignant*')
sig=track('C','c3_atlas31*')
cols=['IFN_ISG','MHC_I_II','Inflam_TNF','Hypoxia','pEMT','CellCycle','OxPhos','Stress_UPR']
lookup={(r['cm'],r['malignant_program']):r for r in d}
def mat(k):
    return np.array([[float(lookup[m,'Mal_'+t][k]) for t in cols] for m in mods])
z=mat('partial_rho_adj')
q=mat('q_bh_all')
assert (q<.05).sum()==48
f=canvas(5.05)
panel(f,'a',.008,.96,'Parenchymal programmes')
panel(f,'b',.58,.96,'Signature genes by lineage')
tree=f.add_axes([.012,.31,.077,.588])
order=dendrogram(linkage(z,method='average',optimal_ordering=True),orientation='left',
                 no_labels=True,link_color_func=lambda k:'#626b75',ax=tree)['leaves']
tree.invert_yaxis()
tree.axis('off')
for obj in tree.collections:obj.set_linewidth(.65)
ms=[mods[i] for i in order]
a=f.add_axes([.181,.31,.37,.588])
im=heat(a,z[order],['IFN','MHC','TNF','Hypoxia','pEMT','Cell cycle','OxPhos','UPR'],ms,div,-.44,.44)
for i,j in np.argwhere(q[order]<.05):
    a.plot(j+.5,i+.5,'o',ms=2.7,mew=0,color='white' if abs(z[order[i],j])>.23 else '#282833')
status=[0 if i+1 in [1,5,9,10] else 1 if i+1 in [2,3,6,7,11,12] else 2 for i in order]
qc=['#459a82','#e2ab56','#9875af']
t=f.add_axes([.094,.31,.014,.588])
heat(t,np.array(status)[:,None],[],[],mpl.colors.ListedColormap(qc),0,2)
key(f,im,[.04,.094,.18,.019],[-.4,0,.4],'Partial ρ')
legend(f,qc,['Pass','Coverage','Seed stability'],.265,.119,3)
f.text(.277,.037,'●   BH q < 0.05',fontsize=7.5,fontfamily='DejaVu Sans')
ls=['CD4T','CD8T','NKILC','MonoMac','DC','Gran','B','Plasma','FibMural','EC']
counts=np.array([[sum(r['cm']==m and r['origin_lineage']==l for r in sig) for l in ls] for m in ms])
assert (counts.sum(axis=1)==30).all()
b=f.add_axes([.643,.31,.34,.588])
heat(b,np.zeros_like(counts),['CD4 T','CD8 T','NK / ILC','Mono / Mac','DC','Gran.','B','Plasma','Fib / mural','EC'],ms,mpl.colors.ListedColormap([pale]),0,1)
for i,j in np.argwhere(counts>0):
    b.scatter(j+.5,i+.5,s=6.2*counts[i,j],color=teal,lw=0)
for n in (2,5,10,15):b.scatter([],[],s=6.2*n,color=teal,lw=0,label=str(n))
b.legend(ncol=4,loc='upper center',bbox_to_anchor=(.50,-.32),title='Genes',columnspacing=.5,handletextpad=0)
save(f,2)

# 3. Pan-cancer and individual cancer effect estimates.
tc=track('C','c3_tcga_pan*')
pc=track('C','c3_tcga_per*')
ep=['OS','PFI','DSS']
data={(r['endpoint'],r['cm']):r for r in tc}
f=canvas(6.15)
panel(f,'a',.008,.963,'TCGA')
a=f.add_axes([.095,.515,.23,.395])
v=[[np.log2(float(data[e,m]['HR_strat_unadj'])) for e in ep] for m in mods]
im=heat(a,v,ep,mods,div,-.28,.28,0)
for i,m in enumerate(mods):
    for j,e in enumerate(ep):
        if float(data[e,m]['q_bh_perm_ep'])<.05:a.text(j+.5,i+.54,'*',ha='center',va='center',fontsize=12)
key(f,im,[.12,.422,.18,.015],[-.25,0,.25],'log₂ HR')
panel(f,'b',.008,.342,'Covariate sensitivity')
b=f.add_axes([.121,.094,.21,.208])
y=strip(b,[m+'  '+e for m in ['CM08','CM04'] for e in ep])
for i,(m,e) in enumerate((m,e) for m in ['CM08','CM04'] for e in ep):
    r=data[e,m]
    x1,x2=[float(r[k]) for k in ['HR_strat_unadj','HR_strat_adj_age_immune']]
    b.plot([x1,x2],[i,i],c=grey,lw=.9)
    for x,c in zip([x1,x2],[blue,red]):b.plot(x,i,'o',color=c,ms=4)
b.set(xlim=(.99,1.38),xticks=[1,1.1,1.2,1.3],xlabel='HR')
legend(f,[blue,red],['Base','Age + immune'],.065,.032,2)
panel(f,'c',.39,.963,'Overall survival by cancer')
d={(r['cm'],r['cancer']):r for r in pc if r['endpoint']=='OS' and r['cm'] in ['CM08','CM04']}
cancers=sorted([k for m,k in d if m=='CM08'],key=lambda k:-float(d['CM08',k]['HR']))
assert len(cancers)==27
for j,(m,c) in enumerate([('CM08',red),('CM04',blue)]):
    a=f.add_axes([.477+j*.266,.094,.235,.796])
    strip(a,cancers if j==0 else ['']*27)
    a.set_xscale('log',base=2)
    a.axvline(1,c=grey,ls='--',lw=.7)
    for i,k in enumerate(cancers):
        r=d[m,k]
        l,s=float(r['logHR']),float(r['se'])
        ci(a,i,np.exp(l),np.exp(l-1.96*s),np.exp(l+1.96*s),c)
    a.set(xlim=(.245,4.1),xticks=[.25,.5,1,2,4],xticklabels=['0.25','0.5','1','2','4'],xlabel='HR (95% CI)')
    a.set_title(m,color=c,weight='bold')
    a.xaxis.set_minor_locator(mpl.ticker.NullLocator())
save(f,3)

# 4. Shared row order across all three spatial measurements.
panels=['TNBC','MEL','RCC']
align={(r['panel'].split('_')[0],r['cn_id'],r['atlas31_cm']):float(r['tme_cosine'])
       for r in track('B','cn_to_atlas31_13*')}
zmat,cos,context,ids=[],[],[],[]
for p in panels:
    cent={r['cn_id']:r for r in track('B',p+'*/cn_centroids*')}
    for r in track('B',p+'*/cn_program*'):
        k=r['cn_id']
        ids.append(p+' '+k[2:])
        keys=['CD8_Tex','CD4_Tph','CD4_Treg','Mye_CXCL9_IFN','Mye_TAM_TREM2','Mye_FOLR2_MRC1',
              'DC_mregDC','CAF_myCAF','CAF_iCAF','EC_tip','EC_venous','Pericyte',
              'Mal_Hypoxia','Mal_IFN','Mal_pEMT','Mal_Cycle']
        zmat.append([float(r['prog_'+key_]) for key_ in keys])
        cos.append([align[p,k,m] for m in mods])
        context.append([float(cent[k]['frac_in_'+s]) for s in ['B_agg','Tumor_core','Stroma_margin']])
assert np.shape(zmat)==(28,16) and np.allclose(np.sum(context,axis=1),1)
f=canvas(7.6)
panel(f,'a',.008,.97,'Neighbourhood programmes')
panel(f,'b',.481,.97,'Atlas31 similarity')
panel(f,'c',.814,.97,'Compartment')
a=f.add_axes([.10,.384,.36,.51])
im=heat(a,zmat,['Tex','Tph','Treg','CXCL9','TREM2','FOLR2','mregDC','myCAF','iCAF','Tip EC',
    'Venous EC','Pericyte','Hypoxia','IFN','pEMT','Cycle'],ids,div,-2,2,65)
key(f,im,[.24,.923,.18,.011],[-2,0,2],'Mean z')
b=f.add_axes([.49,.384,.3,.51])
im=heat(b,cos,mods,[],seq,0,1,65)
for i,j in enumerate(np.argmax(cos,axis=1)):
    b.plot(j+.5,i+.5,'o',ms=3,mew=.5,mec='#222',mfc='white')
key(f,im,[.555,.923,.18,.011],[0,.5,1],'Cosine')
c=f.add_axes([.821,.384,.162,.51])
left=np.zeros(28)
for j,col in enumerate([purple,'#e8ac76','#57aa9e']):
    v=np.array(context)[:,j]
    c.barh(np.arange(28)+.5,v,left=left,color=col,height=.94,lw=0)
    left+=v
c.set(ylim=(28,0),xlim=(0,1),xticks=[0,.5,1],xticklabels=[0,50,100],yticks=[],xlabel='Cells (%)')
c.spines['left'].set_visible(False)
legend(f,[purple,'#e8ac76','#57aa9e'],['B aggregate','Core','Stroma / margin'],.813,.952,1)
for x in [a,b,c]:
    for y in [8,20]:x.axhline(y,c='#202332',lw=.9)
    x.tick_params(labelsize=7)
tn=[r for r in track('B','TNBC*/tnbc_pcr*') if r['scale']=='k10_raw']
assert len(tn)==8
panel(f,'d',.008,.269,'TNBC  ·  chemotherapy')
panel(f,'e',.557,.269,'Adjusted pCR − RD')
a=f.add_axes([.1,.074,.4,.159])
y=strip(a,[r['cn_id'] for r in tn])
for i,r in enumerate(tn):
    vals=[float(r['med_'+k])*100 for k in ['pCR','RD']]
    a.plot(vals,[i,i],c=grey,lw=.7)
    for val,col in zip(vals,[teal,red]):a.plot(val,i,'o',ms=4,c=col)
a.set(xlim=(0,25),xlabel='Median fraction (%)')
legend(f,[teal,red],['pCR','RD'],.32,.286,2)
b=f.add_axes([.652,.074,.324,.159])
strip(b,[r['cn_id'] for r in tn])
b.axvline(0,color=grey,lw=.6)
for i,r in enumerate(tn):
    val=float(r['beta_adj_depth_mal'])
    b.barh(i,val*100,color=teal if val>0 else red,height=.53)
b.set_xlabel('Difference (percentage points)')

save(f,4)

# 5. Clonal dynamics and separate clinical interaction estimates.
tr=track('A','a2*axes*')
axes=['s_H2_Mye_CXCL9_IFN','s_H1_CD4_Tph_CXCL13','s_H3_CD4_Treg','s_H1_CD8_terminal_exhaustion',
      's_H1_ctrl_CD8_cytotoxic','s_H1_ctrl_CD8_naive_mem','s_diff_preex_minus_terminal']
ln=['CXCL9 myeloid','CXCL13 CD4','Treg','Terminal Tex','Cytotoxic CD8','Naïve / memory','GZMK − Tex']
metrics=['delta_exp_ge2','persistence_all','novel_exp_frac_of_post']
td={(r['delta_axis'],r['tcr_metric']):r for r in tr}
f=canvas(5.3)
panel(f,'a',.008,.96,'TCR dynamics')
panel(f,'b',.462,.96,'Change in expanded fraction')
a=f.add_axes([.149,.573,.204,.3])
vals=np.array([[float(td[t,m]['within_src_spearman']) for m in metrics] for t in axes])
im=heat(a,vals,['Expansion','Persistence','New clones'],ln,div,-.5,.5,40)
for i,t in enumerate(axes):
    for j,m in enumerate(metrics):
        if float(td[t,m]['q_bh'])<.05:a.text(j+.5,i+.55,'*',ha='center',va='center',fontsize=13)
key(f,im,[.373,.69,.064,.015],[-.5,0,.5],'ρ')
b=f.add_axes([.518,.573,.371,.3])
strip(b,['']*7)
b.axvline(0,color=grey,lw=.7)
for i,t in enumerate(axes):
    v=vals[i,0]
    r=td[t,metrics[0]]
    b.plot([0,v],[i,i],color=blue if v<0 else red,lw=1.4)
    b.scatter(v,i,s=30,fc=blue if v<0 else red,edgecolors='white',lw=.5,zorder=4)
    b.text(-.04,i,r['n_pats'],transform=b.get_yaxis_transform(),ha='right',va='center')
    b.text(1.05,i,f"{float(r['q_bh']):.4f}",transform=b.get_yaxis_transform(),va='center')
b.text(-.04,1.03,'n',transform=b.transAxes,ha='right',style='italic')
b.text(1.05,1.03,'BH q',transform=b.transAxes)
b.set(xlim=(-.46,.55),xlabel='Source-centred Spearman ρ')
axes+=['s_H1_CD8_pre_exhaustion_GZMK','s_H3_CD8_prolif']
ln+=['GZMK CD8','Cycling CD8']
paired=track('A','a1_paired_change*')
lmm=track('A','a1_lmm_interaction*')
def fixed(table,ep):
    return {r['feature_id']:r for r in table if r['arm_group']=='true_ici' and
            r['endpoint_family']==ep and r['subfamily']=='CD8_strict_9'}
for j,(ep,tl) in enumerate([('imaging_clinical','Imaging'),('pathological','Pathology')]):
    panel(f,'cd'[j],.008+.435*j,.404,tl)
    a=f.add_axes([.15+.304*j,.093,.247,.266])
    strip(a,ln if j==0 else ['']*9)
    a.axvline(0,c=grey,ls='--',lw=.7)
    d=fixed(paired,ep)
    for i,t in enumerate(axes):
        v=[float(d[t][k]) for k in ['mean_dR','mean_dNR']]
        a.plot(v,[i,i],lw=.7,c=grey)
        for x,col in zip(v,[teal,red]):a.plot(x,i,'o',ms=4,c=col)
    a.set(xlim=(-.18,.25),xticks=[-.15,0,.15],xlabel='Mean change')
legend(f,[teal,red],['R','NR'],.266,.421,2)
panel(f,'e',.74,.404,'Time × response')
a=f.add_axes([.764,.093,.209,.266])
z=[[float(fixed(lmm,e)[t]['b3_interaction']) for e in ['imaging_clinical','pathological']] for t in axes]
assert np.max(np.abs(z)) <= .15
im=heat(a,z,['Imaging','Pathology'],[],div,-.15,.15,0)
for i,row in enumerate(z):
    for j,x in enumerate(row):a.text(j+.5,i+.5,f'{x:+.3f}',va='center',ha='center',color='white' if abs(x)>.09 else '#24242a',size=7)
save(f,5)

# 6. Matched axes for each endpoint. Estimates are descriptive.
sens=read('assets/publication/atlas31_abc/sensitivity.tsv')
f=canvas(6.95)
for j,(ep,m,c) in enumerate([('survival','CM03',teal),('response','CM06',blue)]):
    full=[r for r in sens if r['endpoint']==ep and r['omitted_cohort']=='none']
    sub=[r for r in sens if r['endpoint']==ep and r['module']==m]
    per=[r for r in track('C','c3_ici_bulk_'+ep+'_per*') if r['cm']==m]
    per.sort(key=lambda r:-int(r['n'] if not j else int(r['n_R'])+int(r['n_NR'])))
    x=.14+.51*j
    ref=0 if j else 1
    unit='Hedges g' if j else 'HR'
    for k,(top,bottom,height) in enumerate([(.97,.6,.315),(.507,.30,.165),(.22,.062,.132)]):
        title=[['ICI survival','ICI response'],['CM03 by cohort','CM06 by cohort'],['CM03  ·  omit one cohort','CM06  ·  omit one cohort']][k][j]
        panel(f,'abcdef'[k*2+j],.009+.50*j,top,title)
        a=f.add_axes([x,bottom,.319,height])
        a.axvline(ref,c=grey,lw=.65,ls='--')
        if k==1:
            labs=[r['cohort'].split('_')[0] for r in per]+['Pooled']
            strip(a,labs)
            for i,r in enumerate(per):
                if j:
                    est=float(r['hedges_g'])
                    lo,hi=est+np.array([-1,1])*1.96*float(r['se_g'])
                    n=int(r['n_R'])+int(r['n_NR'])
                else:
                    est,lo,hi=[float(r[key_]) for key_ in ('HR','ci95_lo','ci95_hi')]
                    n=int(r['n'])
                ci(a,i,est,lo,hi,c,'s',4+3*np.sqrt(n/347))
                a.text(1.035,i,str(n),transform=a.get_yaxis_transform(),va='center',size=7)
            a.text(1.035,1.015,'n',transform=a.transAxes,style='italic')
            ci(a,4,*[float(sub[0][s]) for s in ['estimate','low','high']],'#232634','D',6)
        else:
            these=full if k==0 else sub[1:]
            strip(a,[r['module'] if k==0 else r['omitted_cohort'].split('_')[0] for r in these])
            for i,r in enumerate(these):
                col=c if k or r['module']==m else '#67778a'
                ci(a,i,*[float(r[s]) for s in ['estimate','low','high']],col,'o',5 if col==c else 3.7)
        lims=[[(.52,1.66),(-.65,.65)],[(.48,2.2),(-1.2,1)],[(.6,1.2),(-.65,.25)]][k][j]
        a.set_xlim(lims)
        a.set_xlabel(unit+' (95% CI)',labelpad=1.3)
        a.xaxis.set_major_locator(mpl.ticker.MaxNLocator(5))
save(f,6)
