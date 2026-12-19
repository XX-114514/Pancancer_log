"""Synthetic tests for l1_rules. Run: python3 -I scripts/v31_l1_lineage_v1/test_l1_rules.py"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import l1_rules as R  # noqa: E402


def reference_decide(c, vote, frac, classes, families):
    """String implementation copied from atlas31/annotate.py, used as the oracle."""
    L = R.L
    voted = L[vote.astype(int)]
    m = L[c['mark']]; top = L[c['top']]; ct = classes[c['ct']]; fam = families[c['ct']]
    ok = (c['best'] >= 0) & (c['margin'] >= .5) & (c['ct'] >= 0) & (c['cov'] >= .6)
    same = (top == voted) & (frac >= .5)
    support = (top == fam) & ok
    strong = (c['gap'] >= .45) & (c['det'] >= 3)
    accepted = ((m != 'Unknown') & (same | support | strong)) | ((c['det'] >= 1) & same & (frac >= .75) & ((c['gap'] >= .08) | support))
    conflict = (top != voted) & (frac >= .8) & ~support
    final = np.where(accepted & ~conflict, top, 'Unknown')
    confidence = np.where(final == 'Unknown', 'review', np.where(same & (strong | support), 'high', 'moderate'))
    subtype = np.where((final == fam) & ok & same & (confidence == 'high'), ct, '')
    return final, confidence, subtype


def test_family():
    assert R.family('Mast cells') == 'Mast' and R.family('pDC') == 'pDC'
    assert R.family('CD16+ NK cells') == 'NK' and R.family('NKT cells') == 'T'
    assert R.family('Plasma cells') == 'Plasma' and R.family('Kupffer cells') == 'Macrophage'
    assert R.family('Tem/Effector helper T cells') == 'T' and R.family('Endothelial cells') == ''


def test_decide_matches_oracle():
    rng = np.random.default_rng(0)
    classes = np.array(['Mast cells', 'pDC', 'CD16+ NK cells', 'Tcm/Naive helper T cells', 'Classical monocytes',
                        'Alveolar macrophages', 'B cells', 'Plasma cells', 'Fibroblasts', ''])
    families = np.array([R.family(c) for c in classes])
    n = 20000
    top = rng.integers(0, 21, n)
    c = dict(top=top.astype('i2'), mark=np.where(rng.random(n) < .6, top, -1).astype('i2'),
             gap=rng.random(n).astype('f') * .8, det=rng.integers(0, 6, n).astype('i1'),
             ct=rng.integers(-1, len(classes) - 1, n).astype('i2'), best=(rng.random(n) * 4 - 1).astype('f'),
             margin=(rng.random(n) * 2).astype('f'), cov=np.float32(.8))
    vote = np.where(rng.random(n) < .7, top, rng.integers(0, 21, n)).astype('f')
    frac = rng.random(n).astype('f')
    f, conf, sub = R.decide(c, vote, frac, classes, families)
    of, oc, os_ = reference_decide(c, vote, frac, classes, families)
    assert (R.L[f] == of).all()
    assert (np.array(['review', 'moderate', 'high'])[conf] == oc).all()
    assert (sub == os_).all()
    assert (f != R.UNKNOWN).any() and (f == R.UNKNOWN).any() and (sub != '').any()
    c['cov'] = np.float32(.5)  # low CellTypist coverage removes support and subtypes
    _, _, sub2 = R.decide(c, vote, frac, classes, families)
    assert (sub2 == '').all()


def test_marker_calls():
    e = np.zeros((3, 21, 8))
    e[0, 0, :3] = 2.0               # T: 3 genes detected, strong
    e[1, 13, :1] = 3.0              # Epithelial: one gene only -> unmarked
    e[2, 4, :4] = 1.5; e[2, 5, :4] = 1.4  # Monocyte vs Macrophage: gap too small
    m = R.marker_calls(e)
    assert m['mark'].tolist() == [0, -1, -1] and m['top'].tolist() == [0, 13, 4]
    assert m['det'].tolist() == [3, 1, 4]
    m2 = R.marker_calls(e.astype('f'), mean=False)
    assert np.array_equal(m['mark'], m2['mark'])


def test_vote_excludes_own_unit():
    owner = np.array([0, 0, 1, 1, 1, 2])
    labels = np.array([5, 5, 3, 3, 4, 3])
    ids = np.array([[0, 1, 2, 3, 4, 5]])
    dist = np.array([[0.1, 0.1, 1.0, 1.0, 1.0, 1.0]])
    v = R.weighted_vote(dist, ids, owner, labels, unit=0, k=3)
    assert v[0, 0] == 3 and abs(v[0, 1] - 2 / 3) < 1e-6   # own-unit label 5 ignored; 3 of first 3 valid: 3,3,4
    assert R.weighted_vote(dist, ids, owner, labels, unit=1, k=4) is None  # only 3 non-own neighbours


def test_combine_flags_only():
    pca = np.array([0, 1, R.UNKNOWN, 7, 9], 'i1')
    scvi = np.array([0, 0, 0, R.UNKNOWN, 9], 'i1')
    lab, why = R.combine(pca, scvi)
    assert np.array_equal(lab, pca)                       # never relabels
    assert why.tolist() == [0, 2, 1, 2, 0]


def test_celltypist_sparse_equals_dense():
    import scipy.sparse as sp
    import pandas as pd
    rng = np.random.default_rng(1)
    n, g, k = 50, 12, 4
    x = sp.random(n, g, density=.4, random_state=2, format='csr', dtype=np.float32)
    x.data = np.log1p(x.data * 30).astype('f')
    genes = pd.Index([f'G{i}' for i in range(g)])
    feats = np.array([f'G{i}' for i in range(0, g, 1)] + ['MISSING'])
    mean_ = rng.random(len(feats)); scale_ = rng.random(len(feats)) + .1
    coef = rng.normal(size=(k, len(feats))); icpt = rng.normal(size=k)
    top = np.zeros(n, int); det = np.ones(n, int)
    out = R.celltypist_calls(x, genes, top, det, feats, mean_, scale_, coef, icpt)
    ok = genes.get_indexer(feats) >= 0
    b = (x.toarray()[:, genes.get_indexer(feats[ok])] - mean_[ok]) / scale_[ok]
    z = b.clip(max=10) @ coef[:, ok].T + icpt
    assert np.array_equal(out['ct'], z.argmax(1)) and np.allclose(out['best'], z.max(1), atol=1e-4)
    assert abs(out['cov'] - ok.mean()) < 1e-12


if __name__ == '__main__':
    for k, f in list(globals().items()):
        if k.startswith('test_'):
            f()
    print('PASS')
