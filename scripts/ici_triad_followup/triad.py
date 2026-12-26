"""Post hoc sensitivity analysis. Argument is the frozen run directory."""
import sys,json,h5py
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import null_space
RUN_DIR=Path(sys.argv[1])
CACHE=RUN_DIR/'cache'
P1=RUN_DIR/'p1_legacy'
FC = json.loads((RUN_DIR / "deliverables/feature_contract.json").read_text())
U = pd.read_csv(CACHE / "unit_cache_meta_private.tsv.gz", sep="\t").set_index("unit_id")
LEG = pd.read_csv(P1 / "unit_legacy_scores_private.tsv.gz", sep="\t").set_index("unit_id")
H5 = h5py.File(CACHE / "unit_compartment_expr_private.h5", "r")
h5_genes = [x.decode() if isinstance(x, bytes) else str(x) for x in H5["genes"][:]]
g2i = {g: i for i, g in enumerate(h5_genes)}
unit_meas_strict = H5["unit_meas_strict"][:].astype(bool)


assert U.index.is_unique and LEG.index.is_unique
assert list(H5["units"].asstr()[:]) == list(U.index)
PROGS_FC = FC["legacy_candidates_contract"]["programs"]
tri_cols = ["s_H1_CD8_terminal_exhaustion", "s_H1_CD4_Tph_CXCL13", "s_H2_Mye_CXCL9_IFN",
            "s_H5_ISG_CD8", "s_H5_ISG_CD4", "s_H5_ISG_Myeloid"]
# Also compute no-shared-gene version of Mye_CXCL9_IFN (remove any gene overlapping H5_ISG or H1_Tex/Tph!)
g_tex = set(PROGS_FC["H1_CD8_terminal_exhaustion"]["genes"])
g_tph = set(PROGS_FC["H1_CD4_Tph_CXCL13"]["genes"])
g_cx9 = set(PROGS_FC["H2_Mye_CXCL9_IFN"]["genes"])
g_isg = set(PROGS_FC["H5_shared_ISG"]["genes"])
print(f"Gene overlaps: Tex&Tph={sorted(g_tex&g_tph)}, Cx9&ISG={sorted(g_cx9&g_isg)}, Cx9&Tex={sorted(g_cx9&g_tex)}, Cx9&Tph={sorted(g_cx9&g_tph)}")

# Compute non-overlapping gene scores on the exact same unit intersection!
def score_comp_genes(comp, glist):
    E = H5[comp]["mean_log1p_cp10k"][:].astype(np.float64)
    nc = H5[comp]["n_cells"][:].astype(int)
    idx = [g2i[g] for g in glist if g in g2i]
    out = np.full(len(U), np.nan)
    for ui in np.flatnonzero(nc >= 20):
        ms = unit_meas_strict[ui, idx]
        if ms.mean() >= 0.80 and ms.sum() >= 3:
            out[ui] = float(np.nanmean(E[ui, [idx[k] for k in range(len(idx)) if ms[k]]]))
    return pd.Series(out, index=U.index)

no_ov_tex = sorted(g_tex - g_tph - g_cx9 - g_isg)
no_ov_tph = sorted(g_tph - g_tex - g_cx9 - g_isg)
no_ov_cx9 = sorted(g_cx9 - g_tex - g_tph - g_isg)
print(f"Non-overlapping gene counts: Tex={len(no_ov_tex)}, Tph={len(no_ov_tph)}, Mye_CXCL9={len(no_ov_cx9)} ({no_ov_cx9})")

tri_df = U[U["is_true_ici"] & U["patient_verified"]].copy()
for c in tri_cols:
    tri_df[c] = LEG.loc[tri_df.index, c]
tri_df["s_tex_noov"] = score_comp_genes("CD8_ab", no_ov_tex).reindex(tri_df.index)
tri_df["s_tph_noov"] = score_comp_genes("CD4_total", no_ov_tph).reindex(tri_df.index)
tri_df["s_cx9_noov"] = score_comp_genes("Myeloid", no_ov_cx9).reindex(tri_df.index)
tri_df = tri_df.dropna(subset=tri_cols + ["s_tex_noov", "s_tph_noov", "s_cx9_noov"]).copy()

# Match SAME-SPECIMEN pre and post per patient (identical unit set for all 3 lineages!)
pre_t = tri_df[tri_df["phase_harmonised"].eq("pre")].groupby(["source", "pat_uid"], as_index=False)[tri_cols + ["s_tex_noov", "s_tph_noov", "s_cx9_noov"]].mean()
post_t = tri_df[tri_df["phase_harmonised"].eq("post")].groupby(["source", "pat_uid"], as_index=False)[tri_cols + ["s_tex_noov", "s_tph_noov", "s_cx9_noov"]].mean()
M_tri = pre_t.merge(post_t, on=["source", "pat_uid"], suffixes=("_pre", "_post"))
sc_t = M_tri.groupby("source").size()
M_tri = M_tri[M_tri["source"].isin(sc_t.index[sc_t >= 5])].reset_index(drop=True)
print(f"Same-specimen 3-lineage paired intersection: {len(M_tri)} patients across {M_tri['source'].nunique()} sources (>=5 pairs/src)")

cols=['s_tex_noov','s_tph_noov','s_cx9_noov']+tri_cols[3:]
rng=np.random.default_rng(20261226)
def analyze(frame, label, extra=False):
    groups=[]
    for src,g in frame.groupby('source'):
        delta=lambda c:g[c+'_post'].values-g[c+'_pre'].values
        y=np.column_stack([delta(c) for c in cols])
        if len(g)<5: continue
        groups.append((src,y))
    print(label,[(s,len(y)) for s,y in groups])
    for i,j in [(0,1),(0,2),(1,2)]:
        blocks=[]
        for src,y in groups:
            x=np.c_[np.ones(len(y)),y[:,3:]]
            if extra: x=np.c_[x,y[:,3-i-j]]
            z=null_space(x.T).T@y[:,[i,j]]
            if len(z): blocks.append((src,z))
        # Conditional rotation under independent isotropic Gaussian residuals within source
        def test(bs):
            a,b=np.vstack([z for _,z in bs]).T
            den=np.linalg.norm(a)*np.linalg.norm(b)
            sim=np.zeros(20000)
            for _,z in bs:
                n=len(z)
                cosine=(rng.choice([-1,1],size=len(sim)) if n==1 else
                        2*rng.beta((n-1)/2,(n-1)/2,len(sim))-1)
                sim+=cosine*np.linalg.norm(z[:,0])*np.linalg.norm(z[:,1])
            return round(float(a@b/den),4),round(float((1+(abs(sim)>=abs(a@b)).sum())/20001),6)
        def corr(bs):
            a,b=np.vstack([z for _,z in bs]).T
            return a@b/np.linalg.norm(a)/np.linalg.norm(b)
        loo=[corr([v for v in blocks if v[0]!=s]) for s,_ in blocks]
        print(i,j,'third',extra,'r,p',test(blocks),'minLOO',round(min(loo),4),
              'df>=6',test([(s,z) for s,z in blocks if len(z)>=6]))
        if not extra:print('src,df,r',[(s,len(z),round(float(corr([(s,z)])),3)) for s,z in blocks])
analyze(M_tri,'all')
analyze(M_tri,'conditional',True)
counts=tri_df.query("phase_harmonised=='post'").groupby(['source','pat_uid']).size().rename('npost')
analyze(M_tri.join(counts,on=['source','pat_uid']).query('npost==1'),'single_post')
print('response categories',tri_df.groupby(['endpoint_family','response']).size().to_dict())
# Equal-weight raw nonoverlap program scores standardized within source.
keys=['source','pat_uid']
base=tri_df.query("phase_harmonised=='pre'").copy()
for data,tag in [(base.groupby(keys)[cols[:3]].mean().reset_index(),'baseline'),
                 (M_tri.assign(**{c:M_tri[c+'_post']-M_tri[c+'_pre'] for c in cols[:3]}),'change')]:
    labels=base[keys+['endpoint_family','response']].drop_duplicates()
    assert not labels.duplicated(keys).any()
    d=data.merge(labels,on=keys,validate='one_to_one')
    d=d[d.response.isin(['R','NR'])]
    for ep,t in d.groupby('endpoint_family'):
        diffs=[]
        sims=[]
        for src,g in t.groupby('source'):
            r=g.response.eq('R').to_numpy()
            if min(r.sum(),(~r).sum())<5:continue
            v=g[cols[:3]].to_numpy()
            z=((v-v.mean(0))/v.std(0,ddof=1)).mean(1)
            z=z/z.std(ddof=1)
            assert np.isfinite(z).all()
            diff=z[r].mean()-z[~r].mean()
            diffs.append(diff)
            perm=rng.permuted(np.tile(z,(20000,1)),axis=1)
            sims.append(perm[:,r].mean(1)-perm[:,~r].mean(1))
            print(tag,ep,src,'R NR diff',r.sum(),(~r).sum(),round(float(diff),4))
        if len(diffs)>=2:
            print(tag,ep,'equal source, p',float(np.mean(diffs)),float((1+(abs(np.mean(sims,axis=0))>=abs(np.mean(diffs))).sum())/20001))
        else: print(tag,ep,'descriptive',len(diffs))
# Stratified patient bootstrap, re-estimate standardization at each draw.
for tag in ['baseline','change','post_given_pre']:
    results=[]
    for src,g in M_tri.merge(labels,on=keys).query("endpoint_family=='pathological' and response in ['R','NR']").groupby('source'):
        r=g.response.eq('R').to_numpy()
        if min(r.sum(),(~r).sum())<5:continue
        pre=g[[c+'_pre' for c in cols[:3]]].to_numpy()
        post=g[[c+'_post' for c in cols[:3]]].to_numpy()
        idx=np.vstack([np.arange(len(g)),np.column_stack([rng.choice(np.where(r==arm)[0],(10000,(r==arm).sum())) for arm in [True,False]])])
        idx[0]=np.r_[np.where(r)[0],np.where(~r)[0]]
        def standard(v):
            return (v-v.mean(1,keepdims=True))/v.std(1,ddof=1,keepdims=True)
        def score(v):
            return standard(standard(v[idx]).mean(2))
        y=score(pre if tag=='baseline' else post-pre if tag=='change' else post)
        if tag=='post_given_pre':
            x=score(pre)
            a=np.broadcast_to(np.arange(len(g))<r.sum(),x.shape)*1.
            a-=a.mean(1,keepdims=True)
            a-=x*(a*x).sum(1,keepdims=True)/(len(g)-1)
            diff=(a*y).sum(1)/(a*a).sum(1)
        else:
            diff=y[:,:r.sum()].mean(1)-y[:,r.sum():].mean(1)
        results.append(diff)
        print('paired pathology',tag,src,round(float(diff[0]),4),np.quantile(diff[1:],[.025,.975]))
    assert len(results)==2
    for what,v in [('mean',np.mean(results,0)),('first minus second',results[0]-results[1])]:
        print(tag,what,round(float(v[0]),4),np.quantile(v[1:],[.025,.975]))
