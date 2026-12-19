"""Synthetic check of bbknn_core.balanced_vote against a naive per-cell implementation."""
import numpy as np
import bbknn_core as core


def naive(x, pc, src, owner, label, own, H, per=2, k=25):
    out = []
    for v in x:
        d = np.sqrt(((pc - v) ** 2).sum(1))
        d[owner == own] = np.inf
        cand = []
        for s in np.unique(src):
            ix = np.flatnonzero(src == s)
            ix = ix[np.argsort(d[ix], kind="stable")][:per]
            cand += [(d[j], j) for j in ix]
        cand.sort()
        cand = [(dd, j) for dd, j in cand[:k] if np.isfinite(dd)]
        sc = np.zeros(H)
        for dd, j in cand:
            sc[label[j]] += 1 / (dd + core.EPS)
        sc /= sc.sum()
        out.append((sc.argmax(), sc.max(), len({src[j] for _, j in cand})))
    return out


def main():
    rng = np.random.default_rng(7)
    n_src, H = 9, 5
    sizes = rng.integers(3, 60, n_src)
    src = np.repeat(np.arange(n_src), sizes)
    owner = src * 3 + rng.integers(0, 3, len(src))  # 3 units per source
    label = rng.integers(0, H, len(src))
    pc = rng.normal(size=(len(src), 6)) + label[:, None] * 1.5
    perm = rng.permutation(len(src))
    pc, src, owner, label = pc[perm], src[perm], owner[perm], label[perm]
    A, S, O, Lb, B = core.sort_anchors_by_source(pc, src, owner, label)
    for own in [owner[0], owner[5], 999]:
        x = rng.normal(size=(37, 6)) * 2
        lab, share, nsrc, nv, dist = core.balanced_vote(x, A, O, Lb, B, own, H, chunk=8)
        ref = naive(x, pc, src, owner, label, own, H)
        assert (lab == [r[0] for r in ref]).all()
        assert np.allclose(share, [r[1] for r in ref], atol=1e-5)
        assert (nsrc == [r[2] for r in ref]).all()
        assert (nv <= 25).all() and np.isfinite(dist).all()
    # decide(): with vote == marker top and share 1, a strong-marker cell keeps its top label
    L = np.array(['T', 'B', 'Unknown'])
    classes = np.array(['CD8 T cells', 'B cells', ''])
    fam = np.array([core.family(c) for c in classes])
    c = dict(mark=np.array([0, 2]), top=np.array([0, 1]), gap=np.array([.5, .0], 'f'),
             det=np.array([3, 0], 'i1'), ct=np.array([0, -1]), best=np.array([1., -1.], 'f'),
             margin=np.array([1., 0.], 'f'), cov=np.float64(.9))
    r = core.decide(c, L, classes, fam, np.array([0, 0]), np.array([1., 1.]))
    assert r['cell_type'].tolist() == ['T', 'Unknown'] and r['confidence'][0] == 'high'
    assert r['immune_subtype'][0] == 'CD8 T cells'
    print("PASS synthetic bbknn_core")


if __name__ == "__main__":
    main()
