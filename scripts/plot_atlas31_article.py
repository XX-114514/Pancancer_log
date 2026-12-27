"""Render six article figures from tracked summaries. Run from repository root."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
import numpy as np

out=Path('assets/publication/atlas31_article')
out.mkdir(parents=True,exist_ok=True)
def rows(pattern):
    path,=Path('.').glob(pattern)
    with path.open() as fp:
        return list(csv.DictReader(fp,delimiter='\t'))
def track(t,p):
    return rows('runs/snapshots/20261227_rerun_track'+t+'*/'+p)
ink='#132e43'
slate='#476377'
line='#d6e2e5'
soft='#f1f6f7'
teal='#00796e'
red='#ad462b'
blue='#3556a1'
gold='#b07b24'
mods=[f'CM{i:02}' for i in range(1,14)]
def colour(m):
    return {'CM03':teal,'CM06':blue,'CM07':blue,'CM08':red,'CM04':red}.get(m,slate)
def txt(x,y,s,size=13,c=ink,b=False,ha='left',**kw):
    return ax.text(x,y,s,fontsize=size*.80,color=c,weight='bold' if b else 'normal',
                   ha=ha,va='center',**kw)
def bar(x,y,w,h,c):
    ax.add_patch(Rectangle((x,y),w,h,fc=c,ec='none',zorder=0))
def rule(x,y,u,v,c=line,lw=.8,style='-'):
    ax.add_line(Line2D([x,u],[y,v],color=c,lw=lw,ls=style,zorder=1))
def dot(x,y,c,r=6,open_=False):
    ax.plot(x,y,'o',ms=r,mec=c,mew=1.35,mfc='white' if open_ else c,zorder=2)
def start(n,tag,title,h):
    global fig,ax,H,num
    H=h
    num=n
    fig=plt.figure(figsize=(12,h/100),facecolor='white')
    ax=fig.add_axes([0,0,1,1],xlim=(0,1200),ylim=(h,0))
    ax.axis('off')
    bar(0,0,1200,7,teal)
    txt(34,39,'ATLAS31     /     '+tag.upper(),14,teal,True)
    txt(1166,39,f'FIGURE   {n:02d}    /    06',14,slate,True,'right')
    txt(32,88,title,27,ink,True)
    rule(34,122,1166,122)
def save(note):
    rule(34,H-56,1166,H-56)
    txt(34,H-29,note,14,slate)
    fig.savefig(out/f'fig{num}.png',dpi=200)
    plt.close(fig)
def label(x,y,s):
    txt(x,y,s,14,slate,True)
def scale(x,y,w,a,b,ticks,ref,h):
    def f(t):return x+(t-a)*w/(b-a)
    for t in ticks:
        rule(f(t),y,f(t),y+h,slate if ref==t else line,1 if t==ref else .6,'--' if t==ref else '-')
        txt(f(t),y-16,f'{t:g}',13,slate,ha='center')
    return f

atlas=rows('releases/atlas31_L4_v1.4/atlas31_L4_v1.4.tsv')
names={'CD4T':'CD4 T','CD8T':'CD8 T','MonoMac':'Monocytes / macrophages',
       'FibMural':'Fibroblasts / mural cells','B':'B cells','DC':'Dendritic cells','EC':'Endothelium',
       'NKILC':'NK / ILC','Gran':'Granulocytes','Plasma':'Plasma cells'}
counts={k:sum(int(r['cells']) for r in atlas if r['group']==k) for k in names}
assert sum(counts.values())==2375295 and len(atlas)==159
start(1,'Reference  ·  L4 v1.4','A common reference for ten cell lineages',626)
for i,(n,t) in enumerate([('2,375,295','reference cells'),('159','annotated clusters'),('136','eligible clusters'),('13','candidate modules')]):
    x=35+295*i
    if i: rule(x-22,149,x-22,212)
    txt(x,166,n,31,ink,True)
    txt(x,204,t,16,slate)
for x,t in [(35,'LINEAGE'),(340,'CELLS IN THE RELEASE'),(862,'CELLS'),(1040,'CLUSTERS')]:
    label(x,256,t)
for i,k in enumerate(sorted(counts,key=counts.get,reverse=True)):
    y=288+28*i
    v=counts[k]
    txt(35,y,names[k],16)
    bar(340,y-7,450,14,soft)
    bar(340,y-7,450*v/max(counts.values()),14,teal)
    txt(928,y,f'{v:,}',16,ink,True,'right')
    txt(1090,y,str(sum(r['group']==k for r in atlas)),16,slate,False,'center')
save('The primary filter retained 2,333,627 cells. Each downstream comparison has its own eligibility criteria.')

mal=track('C','c1_malignant*')
assert len(mal)==104 and sum(float(r['q_bh_all'])<.05 for r in mal)==48
div=LinearSegmentedColormap.from_list('signed',['#24498b','#9bbcdf','#f7f8f7','#efaf82','#a32d23'])
seq=LinearSegmentedColormap.from_list('match',['#f5f8f9','#b7dfda','#339c94','#004952'])
def tile(x,y,w,h,v,mark=False,signed=True):
    col=div(.5+v/.9) if signed else seq(v)
    bar(x+1,y+1,w-2,h-2,col)
    s=f'{v:.2f}'.replace('-0.00','0.00').replace('-','−')+(' *' if mark else '')
    txt(x+w/2,y+h/2,s,15,'white' if (abs(v)>.28 if signed else v>.64) else ink,mark,'center')
start(2,'Discovery  ·  104 comparisons','Malignant programmes vary across the 13 modules',718)
label(35,156,'MODULE')
label(136,156,'ORIGINAL SCREEN')
cols=['IFN_ISG','MHC_I_II','Inflam_TNF','Hypoxia','pEMT','CellCycle','OxPhos','Stress_UPR']
for j,t in enumerate(['IFN','MHC','TNF','Hypoxia','pEMT','Cycling','OxPhos','Stress']):
    txt(376+j*105,156,t,15,slate,True,'center')
for i,m in enumerate(mods):
    y=177+i*34
    c=colour(m)
    bar(35,y+5,4,24,c)
    txt(51,y+17,m,16,c,True)
    status='Passed' if i+1 in [1,5,9,10] else 'Coverage' if i+1 in [2,3,6,7,11,12] else 'Stability'
    txt(136,y+17,status,15,slate)
    for j,t in enumerate(cols):
        r,=[r for r in mal if r['cm']==m and r['malignant_program']=='Mal_'+t]
        tile(324+j*105,y,105,34,float(r['partial_rho_adj']),float(r['q_bh_all'])<.05)
txt(35,641,'48 / 104 comparisons met the permutation threshold.',16,ink,True)
for j in range(240):bar(780+j,633,1.2,15,div(j/239))
txt(769,641,'−0.45',14,blue,True,'right')
txt(1032,641,'+0.45   ρ',14,red,True)
save('* BH q < 0.05 across 104 tests. Coverage and stability identify failed quality checks in the original screen.')

tc=track('C','c3_tcga_pan*')
pc=track('C','c3_tcga_per*')
start(3,'Prognosis  ·  TCGA','Two signatures track adverse outcomes across endpoints',608)
label(35,159,'ENDPOINT')
label(205,159,'SCORE')
label(356,159,'HAZARD RATIO PER SD')
label(805,159,'HR')
label(937,159,'CANCERS WITH HR > 1')
for i,ep in enumerate(['OS','PFI','DSS']):
    y=236+i*110
    bar(32,y-24,1134,97,soft if i%2==0 else '#fafbfc')
    for j,m in enumerate(['CM08','CM04']):
        r,=[r for r in tc if r['cm']==m and r['endpoint']==ep]
        if not j:
            txt(48,y,ep,19,ink,True)
            txt(48,y+32,f"n = {int(r['n_patients']):,}",15,slate)
        ys=y+45*j
        c=colour(m) if not j else blue
        txt(205,ys,m,16,c,True)
        h=float(r['HR_strat_unadj'])
        txt(805,ys,f'{h:.3f}',17,ink,True)
        txt(939,ys,r['n_cancers_HR_gt1']+' / '+r['n_cancers'],15,ink,True)
        vals=[float(a['HR']) for a in pc if a['cm']==m and a['endpoint']==ep]
        assert sum(a>1 for a in vals)==int(r['n_cancers_HR_gt1'])
        for l,v in enumerate(sorted(vals,reverse=True)):
            bar(1013+4.5*l,ys-8,3.3,16,c if v>1 else '#cbd7df')
f=scale(329,208,416,.98,1.30,[1,1.1,1.2,1.3],1,311)
for i,ep in enumerate(['OS','PFI','DSS']):
    for j,m in enumerate(['CM08','CM04']):
        r,=[r for r in tc if r['cm']==m and r['endpoint']==ep]
        y=236+i*110+j*45
        c=red if not j else blue
        lo,h,hi=[f(float(r[k])) for k in ['ci95_lo_desc','HR_strat_unadj','ci95_hi_desc']]
        rule(lo,y,hi,y,c,2.4)
        dot(h,y,c,8)
save('Cancer-stratified Cox estimates with model 95% intervals. All six permutation q values were 0.013 within endpoint.')

sp=rows('assets/publication/atlas31_abc/spatial.tsv')
start(4,'Tissue architecture  ·  Xenium','Vascular neighbourhoods closely resemble CM06 and CM07',600)
label(35,165,'COHORT  /  CN')
label(219,165,'LOCAL COMPOSITION')
focus=['CM03','CM09','CM06','CM07','CM08','CM04']
for j,m in enumerate(focus):txt(555+91*j,165,m,16,ink,True,'center')
label(1075,165,'TOP / 13')
local=['CXCL9 myeloid · CXCL13 CD4','CXCL9 myeloid · CXCL13 CD4','CXCL9 myeloid · Tex CD8',
       'Pericyte · endothelium','Pericyte · tip endothelium','Endothelium · fibroblast',
       'Endothelium · fibroblast','MARCO / TREM2 myeloid']
for i,r in enumerate(sp):
    y=187+42*i+10*(i>=3)+10*(i>=7)
    txt(35,y+21,r['panel']+'   '+r['CN'],16,ink,True)
    txt(219,y+21,local[i],15,slate)
    for j,m in enumerate(focus):
        tile(510+91*j,y,91,42,float(r[m]),signed=False)
    txt(1114,y+21,r['top_match'],16,teal,True,'center')
save('Cosine similarity of cell composition, from 0 to 1. Six modules shown. The last column ranks all 13 for each neighbourhood.')

tr=track('A','a2*axes*')
start(5,'Immune dynamics  ·  paired tumour samples','CD8 clonal expansion tracks a CXCL9 myeloid programme',602)
label(35,161,'PROGRAMME CHANGE')
label(347,161,'PATIENTS')
label(513,161,'CHANGE IN EXPANDED FRACTION')
label(964,161,'SPEARMAN ρ')
label(1105,161,'BH q')
f=scale(502,213,407,-.45,.55,[-.4,-.2,0,.2,.4],0,279)
labels=['CD8 cytotoxic','CD8 terminal exhaustion','CD8 naïve / memory','GZMK minus terminal','CXCL13 CD4','CXCL9 myeloid','CD4 regulatory']
d=[r for r in tr if r['tcr_metric']=='delta_exp_ge2']
assert len(tr)==21 and len(d)==7
keys=['s_H1_ctrl_CD8_cytotoxic','s_H1_CD8_terminal_exhaustion','s_H1_ctrl_CD8_naive_mem','s_diff_preex_minus_terminal','s_H1_CD4_Tph_CXCL13','s_H2_Mye_CXCL9_IFN','s_H3_CD4_Treg']
d=[next(r for r in d if r['delta_axis']==k) for k in keys]
for i,(s,r) in enumerate(sorted(zip(labels,d),key=lambda z:-float(z[1]['within_src_spearman']))):
    y=232+i*40
    rho=float(r['within_src_spearman'])
    passed=float(r['q_bh'])<.05
    c=(teal if rho>0 else blue) if passed else slate
    if i==0:bar(27,y-18,1140,36,'#e0f3ed')
    txt(35,y,s,16,ink,passed)
    txt(390,y,r['n_pats'],16,slate,ha='center')
    rule(f(0),y,f(rho),y,c,2.2)
    dot(f(rho),y,c,7,not passed)
    txt(1014,y,f'{rho:+.3f}',17,c,True,'center')
    txt(1126,y,f"{float(r['q_bh']):.4f}",15,c,passed,'center')
txt(35,519,'Filled points meet q < 0.05 across all 21 comparisons. Positive correlations indicate changes in the same direction.',14,slate)
save('Expansion measures the fraction of CD8 cells in clonotypes observed at least twice. Changes were centred within source.')

sens=rows('assets/publication/atlas31_abc/sensitivity.tsv')
start(6,'External cohorts  ·  immunotherapy','One urothelial cohort carries much of the pooled weight',603)
for i,(ep,m,header,lo,hi,ticks,ref,c) in enumerate([
        ('survival','CM03','CM03    /    Survival HR',.60,1.20,[.6,.8,1,1.2],1,teal),
        ('response','CM06','CM06    /    Response, Hedges g',-.65,.25,[-.6,-.4,-.2,0,.2],0,blue)]):
    x=36+i*588
    txt(x,160,header,20,c,True)
    sub=[r for r in sens if r['endpoint']==ep and r['module']==m]
    assert len(sub)==5
    f=scale(x+166,227,273,lo,hi,ticks,ref,221)
    for j,r in enumerate(sub):
        y=249+44*j
        key=r['omitted_cohort'].split('_')[0]
        if j==0:bar(x-4,y-19,543,38,soft)
        txt(x,y,'All four' if j==0 else '− '+key,15,ink,j==0)
        a,v,b=[float(r[k]) for k in ('low','estimate','high')]
        rule(f(a),y,f(b),y,c,2)
        dot(f(v),y,c,7,j!=0)
        txt(x+529,y,f'{v:.3f}',16,c,True,'right')
    txt(x,483,'IMvigor210 weight',14,slate)
    w=float(sub[0]['largest_weight'])
    bar(x+166,475,273,14,line)
    bar(x+166,475,w*273,14,c)
    txt(x+529,483,f'{w:.1%}',16,c,True,'right')
rule(596,150,596,506)
txt(36,523,'Each open point omits one cohort. Excluding Jung2019 restricts survival to the three overall survival cohorts.',15,slate)
save('Random-effects estimates with descriptive 95% intervals. Negative g indicates lower scores among responders.')
