"""L1 lineage decision: pure functions. The atlas31 rule is reproduced unchanged (atlas31/features.py,
cpu_project.py, annotate.py); only the inputs change (V2 raw counts, V2 embeddings, L0-filtered anchors).
No I/O here so the rule can be tested on synthetic data and regressed against atlas31 outputs."""
import numpy as np

LINEAGES = ['T', 'NK', 'B', 'Plasma', 'Monocyte', 'Macrophage', 'DC', 'pDC', 'Neutrophil', 'Mast', 'Endothelial',
            'Fibroblast', 'Pericyte_SMC', 'Epithelial', 'Melanocytic', 'Glial', 'Neuroendocrine', 'Hepatocyte',
            'Mesothelial', 'Erythroid', 'Platelet']
L = np.array(LINEAGES + ['Unknown'])
UNKNOWN = len(LINEAGES)
FOCAL = ('T', 'NK', 'pDC', 'Mast')  # lineages where the scheme expects scVI to add information
K = 25


def family(c):
    """CellTypist class -> lineage family, verbatim from atlas31/annotate.py."""
    c = c.lower()
    if 'plasma' in c: return 'Plasma'
    if 'pdc' in c: return 'pDC'
    if 'mast cells' == c: return 'Mast'
    if 'nk' in c and 'nkt' not in c: return 'NK'
    if 'b cells' in c: return 'B'
    if 'neutrophil' in c or c == 'granulocytes': return 'Neutrophil'
    if 'macrophage' in c or 'kupffer' in c: return 'Macrophage'
    if 'monocyte' in c or c == 'mono-mac': return 'Monocyte'
    if 'dc' in c: return 'DC'
    if 't cells' in c or c.startswith(('treg', 'cd8', 'mait', 'trm', 'tcm', 'tem', 'gamma-delta', 'nkt')): return 'T'
    return ''


def marker_calls(e, mean=True):
    """e: (n, 21, 8) log1p CP10k marker expression. atlas31 used clip(0,3).sum/8 (float32), V2 raw.py used
    clip(0,3).mean (float64); `mean` selects which so each reproduces its own stored marker exactly."""
    n = e.shape[0]
    scores = e.clip(0, 3).mean(2) if mean else e.clip(0, 3).sum(2) / 8
    top = scores.argmax(1)
    gap = scores.max(1) - np.partition(scores, -2, axis=1)[:, -2]
    det = (e[np.arange(n), top] > .25).sum(1)
    mark = np.where((gap >= .15) & (det >= 2) & (scores.max(1) >= .38), top, -1)
    return dict(mark=mark.astype('i2'), top=top.astype('i2'), gap=gap.astype('f'), det=det.astype('i1'))


def celltypist_calls(x, genes, top, det, features, mean_, scale_, coef_, intercept_):
    """Sparse CellTypist linear scores on immune-looking cells, verbatim from atlas31/features.py.
    x: CSR log1p CP10k with unique gene names `genes` (pandas Index)."""
    n = x.shape[0]
    immune = (top < 10) & (det >= 1)
    prediction = np.full(n, -1, np.int16); best = np.zeros(n, np.float32); margin = best.copy()
    ix = genes.get_indexer(features); ok = ix >= 0
    if ok.mean() >= .5 and immune.any():
        y = x[immune][:, ix[ok]].tocsr()
        sd = scale_[ok]; base = -mean_[ok] / sd
        y.data = np.minimum(y.data / sd[y.indices], 10 - base[y.indices]).astype('f')
        w = coef_[:, ok].T.copy()
        z = y @ w.astype('f') + (base @ w + intercept_)
        prediction[immune] = z.argmax(1)
        best[immune] = z.max(1); margin[immune] = z.max(1) - np.partition(z, -2, axis=1)[:, -2]
    return dict(ct=prediction, best=best, margin=margin, cov=float(ok.mean()))


def weighted_vote(dist, ids, owner, labels, unit, k=K, h=len(LINEAGES)):
    """atlas31 cpu_project vote: first k neighbours not owned by `unit`, weights 1/(d+0.001).
    Returns (winner, share) or None when fewer than k valid neighbours are present (caller re-queries)."""
    valid = owner[ids] != unit
    if valid.sum(1).min() < k:
        return None
    row, col = np.where(valid & (valid.cumsum(1) <= k))
    out = np.zeros((len(ids), h), dtype='f')
    np.add.at(out, (row, labels[ids[row, col]]), 1 / (dist[row, col] + .001))
    out /= out.sum(1, keepdims=True)
    return np.stack([out.argmax(1), out.max(1)], axis=1).astype('f')


def decide(c, vote, frac, classes, families):
    """atlas31/annotate.py decision on integer codes. c: dict with mark, top, gap, det, ct, best, margin, cov.
    Returns final lineage code (UNKNOWN = review), confidence (0 review, 1 moderate, 2 high), subtype class or ''."""
    voted = L[vote.astype(int)]
    m = L[c['mark']]; top = L[c['top']]; ct = classes[c['ct']]; fam = families[c['ct']]
    ok = (c['best'] >= 0) & (c['margin'] >= .5) & (c['ct'] >= 0) & (c['cov'] >= .6)
    same = (top == voted) & (frac >= .5)
    support = (top == fam) & ok
    strong = (c['gap'] >= .45) & (c['det'] >= 3)
    accepted = ((m != 'Unknown') & (same | support | strong)) | ((c['det'] >= 1) & same & (frac >= .75) & ((c['gap'] >= .08) | support))
    conflict = (top != voted) & (frac >= .8) & ~support
    final = np.where(accepted & ~conflict, c['top'], UNKNOWN).astype('i1')
    conf = np.where(final == UNKNOWN, 0, np.where(same & (strong | support), 2, 1)).astype('i1')
    subtype = np.where((final < UNKNOWN) & (top == fam) & ok & same & (conf == 2), ct, '')
    return final, conf, subtype


def combine(pca, scvi):
    """Primary label stays the PCA call; a different scVI call never relabels, it only flags review.
    Returns (label, review_reason) with reason 0 none, 1 PCA Unknown, 2 PCA/scVI disagree."""
    reason = np.where(pca == UNKNOWN, 1, np.where(pca != scvi, 2, 0)).astype('i1')
    return pca.copy(), reason
