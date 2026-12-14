"""Minimal average-linkage (UPGMA) clustering and dendrogram drawing.

scipy is not installed in this environment; this reproduces the two pieces
needed by Figure 3: the leaf order and the branch segments.
"""
import numpy as np


def average_linkage(D):
    """D: square distance matrix. Returns a list of merges
    (left, right, height, size) with ids >= n denoting merged clusters."""
    n = D.shape[0]
    active = {i: [i] for i in range(n)}
    dist = {(i, j): D[i, j] for i in range(n) for j in range(i + 1, n)}
    merges = []
    nxt = n

    def get(a, b):
        return dist[(a, b)] if a < b else dist[(b, a)]

    while len(active) > 1:
        best, bi, bj = np.inf, None, None
        keys = sorted(active)
        for ii in range(len(keys)):
            for jj in range(ii + 1, len(keys)):
                a, b = keys[ii], keys[jj]
                d = get(a, b)
                if d < best:
                    best, bi, bj = d, a, b
        ma, mb = active.pop(bi), active.pop(bj)
        new = ma + mb
        for k in list(active):
            # average over original members
            s = np.mean([D[p, q] for p in new for q in active[k]])
            lo, hi = (k, nxt) if k < nxt else (nxt, k)
            dist[(lo, hi)] = s
        active[nxt] = new
        merges.append((bi, bj, best, len(new)))
        nxt += 1
    return merges


def leaf_order(merges, n):
    """Order leaves so that merged clusters stay contiguous."""
    members = {i: [i] for i in range(n)}
    nxt = n
    for a, b, h, _ in merges:
        members[nxt] = members[a] + members[b]
        nxt += 1
    return members[nxt - 1]


def dendrogram_segments(merges, n, order):
    """Return (segments, max_height). Segments are lists of (x, y) in
    (height, leaf-position) coordinates, ready for a left-facing dendrogram."""
    pos = {leaf: i for i, leaf in enumerate(order)}
    ypos = {i: float(pos[i]) for i in range(n)}
    height = {i: 0.0 for i in range(n)}
    segs = []
    nxt = n
    for a, b, h, _ in merges:
        ya, yb = ypos[a], ypos[b]
        ha, hb = height[a], height[b]
        segs.append([(ha, ya), (h, ya), (h, yb), (hb, yb)])
        ypos[nxt] = (ya + yb) / 2.0
        height[nxt] = h
        nxt += 1
    return segs, merges[-1][2]
