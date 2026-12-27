#!/usr/bin/env python3
"""Pre-execution synthetic calibration test for Track B (kNN CN discovery + compartment-stratified null)."""
import numpy as np
from scipy.spatial import cKDTree
from sklearn.cluster import MiniBatchKMeans
from sklearn.metrics import adjusted_rand_score


def build_knn_comp(xy, state_codes, n_states, k=10):
    tree = cKDTree(xy)
    dists, idx = tree.query(xy, k=k + 1)
    nbr = idx[:, 1:]  # exclude self
    nbr_states = state_codes[nbr]
    comp = np.zeros((len(xy), n_states), dtype=np.float32)
    rows = np.repeat(np.arange(len(xy)), k)
    np.add.at(comp, (rows, nbr_states.ravel()), 1.0 / k)
    return comp


def test_planted_niches_and_stratified_null():
    rng = np.random.default_rng(20261227)
    n_states = 6
    # 3 planted spatial niches (200x200 patches each) + 1 random background patch
    coords, states, true_niche, macro_comp = [], [], [], []
    # Niche 0: Tumor core (state 0=80%, state 1=20%)
    xy0 = rng.uniform([0, 0], [300, 300], size=(1500, 2))
    st0 = rng.choice(n_states, size=1500, p=[0.80, 0.12, 0.02, 0.02, 0.02, 0.02])
    coords.append(xy0); states.append(st0); true_niche.append(np.full(1500, 0)); macro_comp.append(np.full(1500, 0))
    # Niche 1: TLS/B aggregate (state 2=75%, state 3=20%)
    xy1 = rng.uniform([400, 0], [700, 300], size=(1500, 2))
    st1 = rng.choice(n_states, size=1500, p=[0.02, 0.01, 0.75, 0.18, 0.02, 0.02])
    coords.append(xy1); states.append(st1); true_niche.append(np.full(1500, 1)); macro_comp.append(np.full(1500, 1))
    # Niche 2: Stroma immune triad sub-pocket (state 4 & 5 co-localized tightly inside stroma macro_comp=2)
    xy2a = rng.uniform([0, 400], [150, 700], size=(750, 2))
    st2a = rng.choice(n_states, size=750, p=[0.02, 0.02, 0.02, 0.04, 0.45, 0.45])
    # Niche 3: Pure stroma non-triad (state 1=85% inside SAME macro_comp=2!)
    xy2b = rng.uniform([150, 400], [300, 700], size=(750, 2))
    st2b = rng.choice(n_states, size=750, p=[0.05, 0.85, 0.02, 0.04, 0.02, 0.02])
    coords.extend([xy2a, xy2b]); states.extend([st2a, st2b])
    true_niche.extend([np.full(750, 2), np.full(750, 3)])
    macro_comp.extend([np.full(750, 2), np.full(750, 2)])

    xy = np.vstack(coords)
    st = np.concatenate(states)
    tn = np.concatenate(true_niche)
    mc = np.concatenate(macro_comp)

    comp = build_knn_comp(xy, st, n_states, k=10)
    km = MiniBatchKMeans(n_clusters=4, random_state=20261227, n_init=10, batch_size=1024)
    pred = km.fit_predict(comp)
    ari = adjusted_rand_score(tn, pred)
    print(f"[SYNTH B1] Planted 4 niches k=10 ARI = {ari:.4f} (expected > 0.85)")
    assert ari > 0.85, f"Low ARI: {ari}"

    # Verify compartment-stratified null:
    # Co-occurrence of state 4 & state 5 inside macro_comp=2 (true sub-pocket) MUST beat stratified null;
    # Co-occurrence of state 0 & state 1 inside macro_comp=0 (uniformly mixed) MUST NOT beat stratified null!
    tree = cKDTree(xy)
    _, idx = tree.query(xy, k=11)
    nbr = idx[:, 1:]

    def co_score(s_arr, a, b):
        mask_a = s_arr == a
        if not np.any(mask_a):
            return 0.0
        return float((s_arr[nbr[mask_a]] == b).mean())

    obs_true = co_score(st, 4, 5)
    obs_null = co_score(st, 0, 1)
    null_true, null_null = [], []
    comp_idxs = [np.where(mc == c)[0] for c in np.unique(mc)]
    for _ in range(100):
        sp = st.copy()
        for ci in comp_idxs:
            sp[ci] = rng.permutation(sp[ci])
        null_true.append(co_score(sp, 4, 5))
        null_null.append(co_score(sp, 0, 1))
    p_true = (np.sum(np.array(null_true) >= obs_true) + 1) / 101.0
    p_null = (np.sum(np.array(null_null) >= obs_null) + 1) / 101.0
    print(f"[SYNTH B2] Intra-compartment true co-loc (4-5): obs={obs_true:.3f}, null_med={np.median(null_true):.3f}, p={p_true:.4f}")
    print(f"[SYNTH B2] Intra-compartment mixed null (0-1): obs={obs_null:.3f}, null_med={np.median(null_null):.3f}, p={p_null:.4f}")
    assert p_true < 0.05 and p_null > 0.10
    print("ALL TRACK B SYNTHETIC TESTS PASSED.")


if __name__ == "__main__":
    test_planted_niches_and_stratified_null()
