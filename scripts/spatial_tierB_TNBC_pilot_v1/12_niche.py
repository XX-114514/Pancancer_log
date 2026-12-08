"""S2 steps 3-5: within-cohort niches, CM adjacency test, exploratory response contrast.

Usage: python 12_niche.py OUT_DIR S0_RUN_DIR CM_NODES_TSV [--cells PKL] [--tag main] [--threads 8]
Requires OUT_DIR/agreement/gate_A.json with gate_A_pass true (unless --cells points to synthetic data).
"""
import argparse
import json
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import adjusted_rand_score

import niche_lib as N

FIT_PER_PATIENT, MIN_NB = 10_000, 5


def cm_label(node, known):
    """CoVarNet node name -> reference label (marker suffix dropped where the label does not carry it)."""
    s = node.replace('Endo_', 'EC_').replace('Tfh-like_', '').replace('-', '_')
    if s.startswith('Plasma_Ig'):
        return 'Plasma_PC'
    if s in known:
        return s
    return re.sub(r'_[^_]+$', '', s)


def build(d, feats, mode, value, log):
    """Per patient composition; returns fractions for eligible centre cells plus bookkeeping."""
    fi = {l: i for i, l in enumerate(feats)}
    parts, graphs = [], {}
    for pid, g in d.groupby('patient', sort=True):
        codes = g.code.to_numpy()
        C, low, A = N.composition(g[['x', 'y']].to_numpy(), codes, len(feats), mode, value)
        tot = C.sum(1)
        elig = (codes >= 0) & (tot >= MIN_NB)
        F = C[elig] / tot[elig, None]
        parts.append((pid, g.index.to_numpy()[elig], F, low[elig] / (low[elig] + tot[elig])))
        graphs[pid] = (A, codes)
        log(f'{mode}={value} patient {pid}: {int(elig.sum())} eligible of {len(g)}')
    return parts, graphs


def fit_sample(parts, rng):
    idx, F, pat = [], [], []
    for pid, ix, f, _ in parts:
        take = rng.choice(len(ix), size=min(FIT_PER_PATIENT, len(ix)), replace=False)
        idx.append(ix[take]); F.append(f[take]); pat.append(np.repeat(pid, len(take)))
    return np.concatenate(idx), np.vstack(F), np.concatenate(pat)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out'); ap.add_argument('s0'); ap.add_argument('cm')
    ap.add_argument('--cells'); ap.add_argument('--tag', default='main')
    ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--usable'); ap.add_argument('--nperm', type=int, default=10000)
    ap.add_argument('--nsplit', type=int, default=20); ap.add_argument('--ninit-split', type=int, default=10)
    ap.add_argument('--workers', type=int, default=1)
    ap.add_argument('--robust', action='store_true'); ap.add_argument('--merge-epi', action='store_true'); ap.add_argument('--cm-strat', action='store_true')
    ap.add_argument('--prob05', action='store_true'); ap.add_argument('--class-file')
    ap.add_argument('--kmin', type=int, default=6); ap.add_argument('--kmax', type=int, default=20)
    a = ap.parse_args()
    os.environ.setdefault('OMP_NUM_THREADS', str(a.threads))
    out = Path(a.out)
    synthetic = a.cells is not None
    if not synthetic:
        gate = json.loads((out / 'agreement/gate_A.json').read_text())
        if not gate['gate_A_pass']:
            raise SystemExit('gate A not passed: niche discovery not run')
    nd = out / ('niche' if a.tag == 'main' else f'niche_{a.tag}')
    nd.mkdir(parents=True, exist_ok=True)
    logf = open(nd / 'run.log', 'a')

    def log(s):
        print(s, flush=True); logf.write(s + '\n'); logf.flush()

    d = pd.read_pickle(a.cells or out / 'annot/cells_pred_PRIVATE.pkl').reset_index(drop=True)
    if a.tag == 'prob05' or a.prob05:
        d.loc[(d.pred != 'low_depth') & (d.prob < 0.5), 'pred'] = 'low_depth'
    if a.usable:
        usable = [l.strip() for l in open(a.usable)]
    else:
        fl = pd.read_csv(Path(a.s0) / 'gate/TNBC_Xenium5K/final_labels.tsv', sep='\t')
        usable = fl.label[fl.status == 'usable'].tolist()
    if a.merge_epi:
        EPI = 'Epithelial_or_malignant'
        d['pred'] = d.pred.replace({'Malignant': EPI, 'Epithelial_nonmalignant': EPI})
        usable = [EPI] + [l for l in usable if l not in ('Malignant', 'Epithelial_nonmalignant')]
    usable = [l for l in usable if (d.pred == l).any()]
    feats = usable + ['unreliable']
    code = d.pred.map({l: i for i, l in enumerate(usable)}).fillna(len(usable)).astype(int).to_numpy()
    code[(d.pred == 'low_depth').to_numpy()] = -1
    d['code'] = code
    log(f'features: {len(usable)} usable labels + unreliable; cells {len(d)}; '
        f'unreliable fraction of predicted {float((code == len(usable)).sum() / max((code >= 0).sum(), 1)):.3f}')

    rng = np.random.default_rng(N.SEED)
    parts, graphs = build(d, feats, 'radius', 50.0, log)
    idx, F, pat = fit_sample(parts, rng)
    Z, mu, sd = N.zclip(F)
    ktab, k = N.select_k(Z, pat, k_range=list(range(a.kmin, a.kmax + 1)), log=log, n_split=a.nsplit,
                          n_init=a.ninit_split, workers=a.workers)
    ktab.to_csv(nd / 'k_selection.tsv', sep='\t', index=False)
    res = dict(tag=a.tag, k_chosen=k, fit_cells=int(len(idx)), features=feats,
               eligible_cells=int(sum(len(p[1]) for p in parts)))
    if k is None:
        log('no stable niche structure (all split-half ARI < 0.50)')
        (nd / 'summary.json').write_text(json.dumps(res, indent=1))
    else:
        km = N.kmeans(Z, k, N.SEED)
        niche = np.full(len(d), -1)
        lowfrac = np.full(len(d), np.nan)
        for pid, ix, f, lf in parts:
            niche[ix] = km.predict(N.zclip(f, mu, sd)[0])
            lowfrac[ix] = lf
        d['niche'] = niche
        e = d[d.niche >= 0]
        allF = np.vstack([p[2] for p in parts]); alln = np.concatenate([niche[p[1]] for p in parts])
        cen = pd.DataFrame([allF[alln == j].mean(0) for j in range(k)], columns=feats)
        cen.insert(0, 'niche', range(k))
        cnt = e.groupby(['patient', 'niche']).size().unstack(fill_value=0).reindex(columns=range(k), fill_value=0)
        frac = cnt.div(cnt.sum(1), axis=0)
        present = (frac >= 0.01) & (cnt >= 200)
        depth = d.groupby('patient').depth5001.median().reindex(frac.index) if 'depth5001' in d else None
        summ = pd.DataFrame({'niche': range(k), 'cells': cnt.sum(0).to_numpy(),
                             'patients_present': present.sum(0).to_numpy(),
                             'max_patient_share': (cnt / cnt.sum(0)).max(0).to_numpy(),
                             'median_fraction': frac.median(0).to_numpy(),
                             'mean_low_depth_frac': [float(np.nanmean(lowfrac[niche == j])) for j in range(k)]})
        summ['recurrent'] = summ.patients_present >= min(10, max(3, frac.shape[0] // 2))
        summ['patient_specific'] = summ.max_patient_share > 0.5
        if depth is not None:
            summ['spearman_fraction_vs_depth'] = [spearmanr(frac[j], depth).correlation for j in range(k)]
        top = cen.set_index('niche')
        enr = (top - allF.mean(0)) / np.where(allF.std(0) > 0, allF.std(0), 1)
        summ['top_labels'] = [', '.join(f'{l}({top.loc[j, l]:.2f})' for l in enr.loc[j].nlargest(4).index)
                              for j in range(k)]
        cen.to_csv(nd / 'niche_composition.tsv', sep='\t', index=False)
        summ.to_csv(nd / 'niche_summary.tsv', sep='\t', index=False)
        frac.to_csv(nd / 'niche_fraction_per_patient_PRIVATE.tsv', sep='\t')
        d[['cell', 'patient', 'niche']].to_pickle(nd / 'cells_niche_PRIVATE.pkl') \
            if 'cell' in d else None
        log(summ.drop(columns=['top_labels']).to_string())
        for j in range(k):
            log(f'niche {j}: {summ.top_labels[j]}')
        # robustness to the neighbourhood definition (same k)
        rob = {}
        if a.tag == 'main' or a.robust:
            base = pd.Series(niche[idx], index=idx)
            for mode, val in (('radius', 80.0), ('knn', 20)):
                p2, _ = build(d, feats, mode, val, lambda s: None)
                i2, F2, _ = fit_sample(p2, np.random.default_rng(N.SEED))
                Z2, m2, s2 = N.zclip(F2)
                km2 = N.kmeans(Z2, k, N.SEED)
                lab2 = np.full(len(d), -1)
                for pid, ix, f, _ in p2:
                    lab2[ix] = km2.predict(N.zclip(f, m2, s2)[0])
                both = base.index[(lab2[base.index] >= 0)]
                rob[f'ari_{mode}{val:g}'] = float(adjusted_rand_score(base[both], lab2[both]))
                log(f'robustness {mode}={val}: ARI {rob[f"ari_{mode}{val:g}"]:.3f} on {len(both)} cells')
        res.update(rob, niches=int(k), recurrent=int(summ.recurrent.sum()),
                   patient_specific=int(summ.patient_specific.sum()))
        if synthetic and 'zone' in d:
            res['ari_vs_truth'] = float(adjusted_rand_score(d.zone[d.niche >= 0], d.niche[d.niche >= 0]))
            log(f'ARI vs planted zones: {res["ari_vs_truth"]:.3f}')
        # exploratory response contrast
        if 'response' in d and d.response.nunique() == 2 and not synthetic:
            resp = d.groupby('patient').response.first().reindex(frac.index).to_numpy()
            g1 = resp == 'pCR'
            rr = np.random.default_rng(N.SEED + 5)
            rows = []
            for j in summ.niche[summ.recurrent]:
                v = frac[j].to_numpy()
                ob = np.median(v[g1]) - np.median(v[~g1])
                nul = np.array([np.median(v[m]) - np.median(v[~m]) for m in (rr.permutation(g1) for _ in range(a.nperm))])
                rows.append(dict(niche=j, median_pCR=float(np.median(v[g1])), median_RD=float(np.median(v[~g1])),
                                 diff=float(ob), p_perm=float((1 + np.sum(np.abs(nul) >= abs(ob))) / (a.nperm + 1))))
            rt = pd.DataFrame(rows)
            if len(rt):
                o = np.argsort(rt.p_perm.to_numpy()); m = len(rt)
                q = np.minimum.accumulate((rt.p_perm.to_numpy()[o] * m / np.arange(1, m + 1))[::-1])[::-1]
                rt.loc[rt.index[o], 'q_bh'] = np.minimum(q, 1)
            (out / 'response').mkdir(exist_ok=True)
            rt.to_csv(out / f'response/niche_response_exploratory_{a.tag}.tsv', sep='\t', index=False)
            log('exploratory response contrast written')

    # CM adjacency (H1), independent of the clustering
    cmn = pd.read_csv(a.cm, sep='\t')
    if synthetic:
        known = set(usable)
        cf = dict(l.split() for l in open(a.class_file)) if a.class_file else {}
        class8 = np.array([cf.get(l, 'x') for l in usable])
        cmn['label'] = cmn.subCluster
    else:
        ro = pd.read_csv(Path(a.s0) / 'reference/ref_obs.tsv.gz', sep='\t', usecols=['label', 'class8']).drop_duplicates()
        c8 = dict(zip(ro.label, ro.class8))
        known = set(ro.label)
        class8 = np.array([c8.get(l, re.sub(r'_other$', '', l)) for l in usable])
        cmn['label'] = [cm_label(s, known) for s in cmn.subCluster]
    cmn = cmn.drop_duplicates(['cm', 'label'])
    cmn[['cm', 'subCluster', 'label']].assign(in_reference=cmn.label.isin(known), usable=cmn.label.isin(usable)).to_csv(
        (out / ('cm' if a.tag == 'main' else f'cm_{a.tag}')).parent / f'cm_node_mapping_{a.tag}.tsv', sep='\t', index=False)
    unmatched = sorted(set(cmn.label) - set(usable))
    cmn = cmn[cmn.label.isin(usable)]
    cms = sorted(cmn.cm.unique())
    member = np.zeros((len(usable), len(cms)), bool)
    for l, c in zip(cmn.label, cmn.cm):
        member[usable.index(l), cms.index(c)] = True
    E_list = []
    for pid, (A, codes) in graphs.items():
        cc = np.where(codes >= len(usable), -1, codes)
        E_list.append(N.pair_enrichment(A, cc, len(usable)))
    cd = out / ('cm' if a.tag == 'main' else f'cm_{a.tag}')
    cd.mkdir(exist_ok=True)
    Emed = pd.DataFrame(np.nanmedian(np.stack(E_list), 0), index=usable, columns=usable)
    Emed.to_csv(cd / 'pair_enrichment_median_log2.tsv', sep='\t')
    test, dpat = N.cm_test(E_list, member, class8, a.nperm, strat=a.cm_strat)
    test.update(labels_with_cm=int((member.sum(1) > 0).sum()), cms=len(cms), unmatched_cm_nodes=unmatched,
                supported=bool(test['n_patients'] >= 20 and test['p'] < 0.05 and test['frac_positive'] >= 0.60))
    rows = []
    for ci, c in enumerate(cms):
        keep = member.sum(1) > 0
        S = np.full((len(usable), len(usable)), np.nan)
        ii = np.where(keep)[0]
        S[np.ix_(ii, ii)] = 0
        jj = np.where(member[:, ci])[0]
        S[np.ix_(jj, jj)] = 1
        dd = N.cm_statistic(E_list, S)
        rows.append(dict(cm=c, n_labels=int(len(jj)), labels=','.join(np.array(usable)[jj]),
                         stat=float(np.nanmedian(dd)) if np.isfinite(dd).any() else np.nan,
                         frac_positive=float(np.nanmean(dd > 0)) if np.isfinite(dd).any() else np.nan,
                         n_patients=int(np.isfinite(dd).sum())))
    pd.DataFrame(rows).to_csv(cd / 'per_cm_descriptive.tsv', sep='\t', index=False)
    (cd / 'cm_test.json').write_text(json.dumps(test, indent=1))
    log('CM adjacency test: ' + json.dumps(test))
    res['cm_test'] = test
    (nd / 'summary.json').write_text(json.dumps(res, indent=1, default=str))
    log('NICHE_DONE')


if __name__ == '__main__':
    main()
