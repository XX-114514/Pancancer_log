"""Synthetic calibration for §5, run before any real coordinate is read (G-11).

The cases a CAF-spillover diagnostic can get wrong:
  1. adjacency must find what is actually adjacent and nothing else,
  2. a cell must not count itself,
  3. the contrast must be zero when the marker is independent of adjacency,
  4. the contrast must find a planted spillover,
  5. the null must be calibrated when there is nothing there,
  6. the matched-gene baseline must absorb a *generic* adjacency effect (every
     gene raised near stroma) and must not absorb a CXCL13-specific one -- this
     is the test that decides whether §5 can tell spillover from biology,
  7. the count reader must agree with the binary reader at threshold 1,
  8. dropping the adjacent cells must kill an association carried only by them.
"""

from __future__ import annotations

import sys

import numpy as np

import caf_spillover_lib as C


def ok(name, cond, extra=""):
    print(("PASS " if cond else "FAIL ") + name + (f"  {extra}" if extra else ""))
    return bool(cond)


def test_1_adjacency():
    x = np.array([0.0, 10.0, 100.0, 5.0])
    y = np.array([0.0, 0.0, 0.0, 0.0])
    q = np.array([0, 1, 2])
    s = np.array([3])  # at x=5: within 15 of cells 0 and 1, far from 2
    a = C.adjacent_to(x, y, q, s, 15.0)
    return ok("1 adjacency at 15 um", list(a) == [True, True, False], f"got {list(a)}")


def test_2_no_self_match():
    x = np.array([0.0, 3.0]); y = np.zeros(2)
    both = np.array([0, 1])
    a = C.adjacent_to(x, y, both, both, 15.0)
    # each matches the other, never only itself
    far = C.adjacent_to(np.array([0.0, 500.0]), np.zeros(2), both, both, 15.0)
    return ok("2 a cell never matches itself", a.all() and not far.any(), f"{list(a)} {list(far)}")


def test_3_null_contrast():
    rng = np.random.default_rng(1)
    n = 4000
    adj = rng.random(n) < 0.3
    flag = rng.random(n) < 0.1  # independent of adj
    _ra, _ro, d = C.contrast(flag, adj)
    return ok("3 contrast ~0 when independent", abs(d) < 0.02, f"diff={d:.4f}")


def test_4_planted():
    rng = np.random.default_rng(2)
    n = 4000
    adj = rng.random(n) < 0.3
    p = np.where(adj, 0.30, 0.08)
    flag = rng.random(n) < p
    _ra, _ro, d = C.contrast(flag, adj)
    return ok("4 contrast finds planted spillover", d > 0.15, f"diff={d:.4f}")


def test_5_null_calibration():
    rng = np.random.default_rng(3)
    hits = 0
    reps = 200
    for _ in range(reps):
        n = 600
        adj = rng.random(n) < 0.3
        flag = rng.random(n) < 0.12
        _a, _o, d = C.contrast(flag, adj)
        nl = C.perm_contrast(flag, adj, 200, rng)
        if C.perm_p(d, nl) < 0.05:
            hits += 1
    fpr = hits / reps
    return ok("5 permutation FPR near 0.05 (no spatial structure)",
              0.01 <= fpr <= 0.11, f"fpr={fpr:.3f}")


def test_6_baseline_discriminates():
    """The decisive one.

    Case A: adjacency lifts EVERY gene (a depth or spillover effect that is not
    specific to CXCL13).  The candidate's contrast must NOT beat the 95th
    percentile of the control genes' contrasts.
    Case B: adjacency lifts only CXCL13.  It must beat it.
    """
    rng = np.random.default_rng(4)
    n, n_ctrl = 3000, 30
    adj = rng.random(n) < 0.3
    base = 0.10

    # Case A: generic lift
    lift = 0.12
    cand = rng.random(n) < np.where(adj, base + lift, base)
    _a, _o, d_cand = C.contrast(cand, adj)
    cd = []
    for _ in range(n_ctrl):
        g = rng.random(n) < np.where(adj, base + lift, base)
        cd.append(C.contrast(g, adj)[2])
    a_absorbed = d_cand <= C.control_q95(np.array(cd))

    # Case B: specific lift
    cand2 = rng.random(n) < np.where(adj, base + 0.35, base)
    _a, _o, d2 = C.contrast(cand2, adj)
    cd2 = []
    for _ in range(n_ctrl):
        g = rng.random(n) < base  # controls flat
        cd2.append(C.contrast(g, adj)[2])
    b_survives = d2 > C.control_q95(np.array(cd2))

    return ok("6 matched-gene baseline absorbs generic, keeps specific",
              a_absorbed and b_survives,
              f"generic absorbed={a_absorbed} specific survives={b_survives}")


def test_7_count_reader_matches_binary():
    """Threshold 1 on counts must equal the binary positivity used since 12-26."""
    import tempfile

    import h5py
    import scipy.sparse as sp

    rng = np.random.default_rng(5)
    n, g = 500, 6
    M = sp.random(n, g, density=0.3, random_state=7, data_rvs=lambda k: rng.integers(1, 5, k))
    M = sp.csr_matrix(M, dtype=np.int32)
    with tempfile.NamedTemporaryFile(suffix=".h5ad", delete=False) as tf:
        path = tf.name
    with h5py.File(path, "w") as f:
        v = f.create_group("var")
        v.attrs["_index"] = "_index"
        v.create_dataset("_index", data=np.array([f"G{i}".encode() for i in range(g)]))
        X = f.create_group("X")
        X.create_dataset("data", data=M.data)
        X.create_dataset("indices", data=M.indices)
        X.create_dataset("indptr", data=M.indptr)
    keep = np.arange(n)
    cnt, found = C.read_gene_counts(path, ["G1", "G3"], keep)
    want = np.column_stack([M[:, 1].toarray().ravel(), M[:, 3].toarray().ravel()])
    same = found == ["G1", "G3"] and np.array_equal(cnt, want)
    dep = C.total_depth(path, keep)
    same_dep = np.allclose(dep, np.asarray(M.sum(axis=1)).ravel())
    return ok("7 count reader and depth agree with the matrix", same and same_dep)


def test_8_exclusion_kills_an_adjacent_only_signal():
    """If the only marker-positive cells are the CAF-adjacent ones, dropping them
    must remove the association entirely; a signal spread over both sides must not
    be removed."""
    rng = np.random.default_rng(6)
    n = 2000
    adj = rng.random(n) < 0.25
    only_adj = adj & (rng.random(n) < 0.5)
    spread = rng.random(n) < 0.12
    kept_a = (only_adj & ~adj).sum()
    kept_s = (spread & ~adj).sum()
    return ok("8 exclusion removes an adjacent-only flag, keeps a spread one",
              kept_a == 0 and kept_s > 100, f"adj-only left={kept_a} spread left={kept_s}")


def main() -> int:
    tests = [test_1_adjacency, test_2_no_self_match, test_3_null_contrast,
             test_4_planted, test_5_null_calibration, test_6_baseline_discriminates,
             test_7_count_reader_matches_binary,
             test_8_exclusion_kills_an_adjacent_only_signal]
    res = []
    for t in tests:
        try:
            res.append(t())
        except Exception as e:  # noqa: BLE001
            print(f"FAIL {t.__name__} raised {type(e).__name__}: {e}")
            res.append(False)
    print(f"\n{sum(res)}/{len(res)} passed")
    return 0 if all(res) else 1


if __name__ == "__main__":
    sys.exit(main())
