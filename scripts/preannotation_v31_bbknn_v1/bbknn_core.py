"""Batch-balanced (BBKNN-style) anchor voting and the v3.1 decision rule.

Pure numpy/pandas; no server paths. Imported by project_bbknn.py, annotate_bbknn.py
and the synthetic test.

Neighbour definition matches atlas31/benchmark.py's BBKNN comparator
(bbknn.matrix.bbknn, neighbors_within_batch=2, exact search, then the nearest
distinct neighbours by distance): for every query cell take the 2 nearest marker
anchors from each source, excluding anchors owned by the query's own unit, then
keep the K nearest of those candidates. Weights and K follow atlas31/cpu_project.py
(K=25, w = 1/(d+0.001)), so the PCA and BBKNN votes differ only in which anchors vote.
"""
import numpy as np

EPS = 0.001


def sort_anchors_by_source(pc, source_ids, owner, label):
    """Return anchor arrays sorted by source plus [start, end) block bounds."""
    order = np.argsort(source_ids, kind="stable")
    s = source_ids[order]
    starts = np.flatnonzero(np.r_[True, s[1:] != s[:-1]])
    ends = np.r_[starts[1:], len(s)]
    return (np.ascontiguousarray(pc[order], dtype=np.float32), s, owner[order],
            label[order], np.stack([starts, ends], 1))


def balanced_vote(x, anchors, a_owner, a_label, blocks, own_unit, n_labels,
                  per_source=2, k=25, chunk=512):
    """Vote over batch-balanced anchor neighbours.

    Returns (vote_label, vote_share, n_voter_sources, n_voters, mean_voter_dist).
    vote_share is the winning label's share of the inverse-distance weight.
    """
    x = np.ascontiguousarray(x, dtype=np.float32)
    n = len(x)
    a2 = (anchors.astype(np.float64) ** 2).sum(1)
    own = a_owner == own_unit
    block_of = np.empty(len(anchors), dtype=np.int32)
    for b, (s0, s1) in enumerate(blocks):
        block_of[s0:s1] = b
    out_lab = np.zeros(n, dtype=np.int16)
    out_share = np.zeros(n, dtype=np.float32)
    out_nsrc = np.zeros(n, dtype=np.int16)
    out_nv = np.zeros(n, dtype=np.int16)
    out_dist = np.zeros(n, dtype=np.float32)
    for c0 in range(0, n, chunk):
        q = x[c0:c0 + chunk].astype(np.float64)
        d2 = (q ** 2).sum(1)[:, None] + a2[None, :] - 2.0 * (q @ anchors.T.astype(np.float64))
        np.maximum(d2, 0.0, out=d2)
        d2[:, own] = np.inf
        cand_i, cand_d = [], []
        for s0, s1 in blocks:
            blk = d2[:, s0:s1]
            m = min(per_source, s1 - s0)
            if m < (s1 - s0):
                part = np.argpartition(blk, m - 1, axis=1)[:, :m]
            else:
                part = np.broadcast_to(np.arange(s1 - s0), (len(q), s1 - s0))
            cand_i.append(part + s0)
            cand_d.append(np.take_along_axis(blk, part, 1))
        ci = np.concatenate(cand_i, 1)
        cd = np.concatenate(cand_d, 1)
        kk = min(k, ci.shape[1])
        sel = np.argsort(cd, axis=1, kind="stable")[:, :kk]
        ni = np.take_along_axis(ci, sel, 1)
        nd = np.sqrt(np.take_along_axis(cd, sel, 1))
        valid = np.isfinite(nd)
        w = np.where(valid, 1.0 / (np.where(valid, nd, 0.0) + EPS), 0.0)
        score = np.zeros((len(q), n_labels))
        rows = np.repeat(np.arange(len(q)), kk)
        np.add.at(score, (rows, a_label[ni].ravel()), w.ravel())
        tot = score.sum(1)
        if (tot <= 0).any():
            raise ValueError("cell without any valid anchor neighbour")
        score /= tot[:, None]
        sl = slice(c0, c0 + len(q))
        out_lab[sl] = score.argmax(1)
        out_share[sl] = score.max(1)
        out_nv[sl] = valid.sum(1)
        out_dist[sl] = np.nanmean(np.where(valid, nd, np.nan), 1)
        b = np.where(valid, block_of[ni], -1)
        out_nsrc[sl] = [len(set(r[r >= 0].tolist())) for r in b]
    return out_lab, out_share, out_nsrc, out_nv, out_dist


def decide(c, L, classes, families, vote, frac):
    """The atlas31/annotate.py decision rule, unchanged, as a pure function.

    c: calls.npz mapping; L: lineage labels incl. 'Unknown' last; vote/frac: neighbour vote.
    Returns dict of arrays: marker, top, voted, ct, fam, cell_type, confidence, immune_subtype.
    """
    voted = L[np.asarray(vote).astype(int)]
    m = L[c["mark"]]
    top = L[c["top"]]
    ct = classes[c["ct"]]
    fam = families[c["ct"]]
    ok = (c["best"] >= 0) & (c["margin"] >= .5) & (c["ct"] >= 0) & (c["cov"] >= .6)
    same = (top == voted) & (frac >= .5)
    support = (top == fam) & ok
    strong = (c["gap"] >= .45) & (c["det"] >= 3)
    accepted = ((m != "Unknown") & (same | support | strong)) | (
        (c["det"] >= 1) & same & (frac >= .75) & ((c["gap"] >= .08) | support))
    conflict = (top != voted) & (frac >= .8) & ~support
    final = np.where(accepted & ~conflict, top, "Unknown")
    confidence = np.where(final == "Unknown", "review",
                          np.where(same & (strong | support), "high", "moderate"))
    subtype = np.where((final == fam) & ok & same & (confidence == "high"), ct, "")
    return dict(marker=m, top=top, voted=voted, ct=ct, fam=fam, cell_type=final,
                confidence=confidence, immune_subtype=subtype)


def family(c):
    """Copied verbatim from atlas31/annotate.py (CellTypist class -> lineage)."""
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
