"""Run from repository root. Public aggregate inputs only. Requires scipy, numpy, matplotlib."""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import false_discovery_control, norm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = Path('assets/publication/atlas31_abc')
out.mkdir(parents=True, exist_ok=True)
root = Path('runs/snapshots')
mods = [f'CM{i:02d}' for i in range(1,14)]

def read(track, glob):
    path, = root.glob('20261227_rerun_track'+track+'*/'+glob)
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))

def check(rows, p, q, key=None):
    for group in sorted({r.get(key) for r in rows}):
        sub = [r for r in rows if r.get(key)==group]
        adj = false_discovery_control([float(r[p]) for r in sub])
        assert np.allclose(adj,[float(r[q]) for r in sub], atol=1e-9, rtol=0), (q, group)
        print(q,group,len(sub),sum(adj<.05))

mal = read('C','c1_malignant*')
tc = read('C','c3_tcga_pan*')
check(mal,'p_perm','q_bh_all')
check(tc,'p_perm_unadj','q_bh_perm_ep','endpoint')
check(read('A','a2*axes*'),'p_perm','q_bh')
check(read('B','TNBC*/tnbc*'),'p_perm_adj','q_bh_adj','scale')

def fit(sub, survival):
    y = np.array([float(r['logHR' if survival else 'hedges_g']) for r in sub])
    v = np.array([float(r['se' if survival else 'se_g'])**2 for r in sub])
    def dev(t):
        w = 1/(v+t)
        return np.log(v+t).sum()+np.log(w.sum())+w@((y-np.average(y,weights=w))**2)
    opt = minimize_scalar(dev,bounds=(0,10),method='bounded',options={'xatol':1e-13})
    assert opt.success and opt.x < 9.99
    t = min([0,opt.x],key=dev)
    w = 1/(v+t)
    mu,se = np.average(y,weights=w),1/np.sqrt(w.sum())
    vals = mu+np.array([0,-1.96,1.96])*se
    return [*(np.exp(vals) if survival else vals),2*norm.sf(abs(mu/se)),max(w)/sum(w)]

results = []
for endpoint in ['survival','response']:
    rows = read('C','c3_ici_bulk_'+endpoint+'_per*')
    original = read('C','c3_ici_bulk_'+endpoint+'_meta*')
    check(original,'p_reml_desc','q_bh_13cm')
    for omit in ['none']+sorted({r['cohort'] for r in rows}):
        stats = []
        for cm in mods:
            sub = [r for r in rows if r['cm']==cm and r['cohort']!=omit]
            assert len(sub)==(4 if omit=='none' else 3)
            stats.append(fit(sub,endpoint=='survival'))
        for cm, res, q in zip(mods,stats,false_discovery_control([s[3] for s in stats])):
            orig = next(r for r in original if r['cm']==cm)
            est = float(orig['HR_reml' if endpoint=='survival' else 'hedges_g_reml'])
            results.append([endpoint,omit,cm,*res,q,est if omit=='none' else 'NA'])
            if omit=='none' and abs(res[0]-est)>1e-5:
                print('Difference',cm,endpoint,res[0],est)
with (out/'sensitivity.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow('endpoint omitted_cohort module estimate low high model_p largest_weight model_q original_full_estimate'.split())
    w.writerows(results)
align=read('B','cn_to*13*')
with (out/'spatial.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow(['panel','CN','top_match',*mods])
    for panel,cn in [('TNBC','CN08'),('MEL','CN05'),('RCC','CN05'),('TNBC','CN03'),('MEL','CN11'),('MEL','CN08'),('RCC','CN08'),('MEL','CN04')]:
        d={r['atlas31_cm']:float(r['tme_cosine']) for r in align if r['panel'].startswith(panel+'_') and r['cn_id']==cn}
        w.writerow([panel,cn,max(d,key=d.get),*[round(d[m],4) for m in mods]])

plt.rcParams.update({'font.size':10,'text.color':'#142d40','axes.edgecolor':'white'})
def matrix(ax, vals, cols, title, center, span, marks, labels):
    ax.imshow(vals, cmap='RdBu_r',vmin=center-span,vmax=center+span,aspect='auto')
    ax.set_xticks(range(len(cols)),cols,rotation=38,ha='left',rotation_mode='anchor')
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(labels)),labels)
    ax.tick_params(length=0,pad=5)
    ax.set_title(title,loc='left',fontweight='bold',pad=14,fontsize=13)
    for (i,j),x in np.ndenumerate(vals):
        ax.text(j,i,f'{x:.2f}'+('*' if marks[i,j] else ''),ha='center',va='center',
                fontsize=9,color='white' if abs(x-center)>.62*span else '#112837')
    ax.set_xticks(np.arange(.5,len(cols)),minor=True)
    ax.set_yticks(np.arange(.5,len(labels)),minor=True)
    ax.grid(which='minor',color='white')
    ax.tick_params(which='minor',length=0)

def arrays(rows, cols, key, value, q):
    d={(r['cm'],r[key]):r for r in rows}
    return [np.array([[float(d[m,c][k]) for c in cols] for m in mods]) for k in [value,q]]

fig,axs=plt.subplots(1,3,figsize=(14,7.8),gridspec_kw={'width_ratios':[8,3,2]})
fig.subplots_adjust(left=.065,right=.98,top=.74,bottom=.14,wspace=.23)
x,q=arrays(mal,['Mal_'+c for c in ['IFN_ISG','MHC_I_II','Inflam_TNF','Hypoxia','pEMT','CellCycle','OxPhos','Stress_UPR']],'malignant_program','partial_rho_adj','q_bh_all')
matrix(axs[0],x,['IFN','MHC','TNF','Hypoxia','pEMT','Cell cycle','OxPhos','UPR'],'A   Atlas31  /  partial ρ',0,.45,q<.05,mods)
x,q=arrays(tc,['OS','PFI','DSS'],'endpoint','HR_strat_unadj','q_bh_perm_ep')
matrix(axs[1],x,['OS','PFI','DSS'],'B   TCGA  /  HR',1,.23,q<.05,mods)
x=np.array([[r[3] for r in results if r[1]=='none' and r[2]==m] for m in mods])
matrix(axs[2],x-[1,0],['HR − 1','g'],'C   ICI  /  estimates',0,.36,np.zeros_like(x),mods)
fig.text(.02,.946,'Atlas31   /   Malignant programmes and clinical associations',size=19,weight='bold')
fig.text(.02,.068,'* Permutation BH q < 0.05 within the 104 tests in A or within each endpoint in B. Colours use panel-specific ranges.',size=11)
fig.text(.02,.032,'C shows descriptive estimates only. Survival combines OS and PFS. Negative g indicates lower scores among responders.',size=11)
fig.savefig(out/'overview.png',dpi=180)
fig,axs=plt.subplots(1,2,figsize=(12,4.5))
fig.subplots_adjust(left=.16,right=.97,bottom=.23,top=.76,wspace=.62)
for ax,cm,ep,ref in zip(axs,['CM03','CM06'],['survival','response'],[1,0]):
    rs=[r for r in results if r[0]==ep and r[2]==cm]
    for i,r in enumerate(rs):
        color='#006960' if i==0 else '#375978'
        ax.plot(r[4:6],[i,i],lw=2,color=color)
        ax.scatter(r[3],i,s=55,color=color,zorder=3)
    ax.set_yticks(range(len(rs)),['All four']+['Omit '+r[1].split('_')[0] for r in rs[1:]])
    ax.set_ylim(4.6,-.6)
    ax.axvline(ref,ls='--',color='#838c98')
    ax.grid(axis='x',alpha=.2)
    ax.set_title(cm+'   /   '+('Survival HR' if ref else 'Response, Hedges g'),weight='bold')
fig.text(.02,.91,'How much does each cohort contribute?',size=17,weight='bold')
fig.text(.02,.045,'Descriptive REML estimates and normal-reference 95% intervals. Omitting Jung2019 restricts survival to overall survival.',size=10)
fig.savefig(out/'influence.png',dpi=180)
