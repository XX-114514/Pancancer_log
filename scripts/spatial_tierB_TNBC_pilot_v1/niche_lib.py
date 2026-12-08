"""Neighbourhood composition, k-means niches with split-half selection, and the CM adjacency statistic."""
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score
from sklearn.neighbors import NearestNeighbors

SEED = 20261209
K_RANGE = list(range(6, 21))


def neighbour_graph(xy, mode, value):
    """CSR adjacency including self. mode 'radius' (um) or 'knn' (k neighbours + self)."""
    nn = NearestNeighbors().fit(xy)
    if mode == 'radius':
        A = nn.radius_neighbors_graph(xy, radius=value, mode='connectivity')
    else:
        A = nn.kneighbors_graph(xy, n_neighbors=min(value + 1, len(xy)), mode='connectivity')
    A = A.maximum(sp.eye(A.shape[0], format='csr'))
    return A.tocsr()


def composition(xy, codes, n_feat, mode='radius', value=50.0):
    """codes: -1 = low_depth (excluded from denominators), else feature index. Returns counts (n x n_feat), n_low."""
    A = neighbour_graph(xy, mode, value)
    ok = codes >= 0
    H = sp.csr_matrix((np.ones(ok.sum()), (np.where(ok)[0], codes[ok])), shape=(len(codes), n_feat))
    C = np.asarray((A @ H).todense())
    low = np.asarray(A @ (~ok).astype(float)).ravel()
    return C, low, A


def zclip(F, mu=None, sd=None):
    if mu is None:
        mu, sd = F.mean(0), F.std(0)
        sd = np.where(sd > 0, sd, 1.0)
    return np.clip((F - mu) / sd, -3, 3), mu, sd


def kmeans(Z, k, seed, n_init=10):
    return KMeans(n_clusters=k, n_init=n_init, random_state=seed).fit(Z)


def _one_k(Z, splits, k, seed, n_init):
    ari = []
    for i, h in enumerate(splits):
        a = kmeans(Z[h], k, seed + i, n_init).predict(Z)
        b = kmeans(Z[~h], k, seed + 1000 + i, n_init).predict(Z)
        ari.append(adjusted_rand_score(a, b))
    return dict(k=k, ari_mean=float(np.mean(ari)), ari_min=float(np.min(ari)))


def select_k(Z, patient, k_range=K_RANGE, n_split=20, seed=SEED, log=print, n_init=10, workers=1):
    """Split-half stability: fit on each half of the patients, assign all cells, ARI between assignments."""
    from joblib import Parallel, delayed
    rng = np.random.default_rng(seed)
    pats = np.unique(patient)
    splits = []
    for _ in range(n_split):
        perm = rng.permutation(pats)
        splits.append(np.isin(patient, perm[:len(pats) // 2]))
    rows = Parallel(n_jobs=workers)(delayed(_one_k)(Z, splits, k, seed, n_init) for k in k_range)
    for r in rows:
        log(f'k={r["k"]} split-half ARI mean {r["ari_mean"]:.3f} min {r["ari_min"]:.3f}')
    t = pd.DataFrame(rows)
    best = t.ari_mean.max()
    chosen = None if best < 0.50 else int(t.k[t.ari_mean >= best - 0.02].max())
    return t, chosen


def pair_enrichment(A, codes, n_feat, min_cells=50):
    """log2 observed/expected for ordered (centre a, neighbour b) pairs, self-pairs removed; symmetrised."""
    ok = codes >= 0
    idx = np.where(ok)[0]
    H = sp.csr_matrix((np.ones(len(idx)), (idx, codes[idx])), shape=(len(codes), n_feat))
    B = (A - sp.diags(A.diagonal())).tocsr()
    B.eliminate_zeros()
    M = np.asarray((H.T @ B @ H).todense())
    n = np.asarray(H.sum(0)).ravel()
    tot = M.sum()
    f = n / max(n.sum(), 1)
    with np.errstate(divide='ignore', invalid='ignore'):
        E = np.log2((M + 0.5) / (tot * np.outer(f, f) + 0.5))
    E = (E + E.T) / 2
    bad = n < min_cells
    E[bad, :] = np.nan
    E[:, bad] = np.nan
    np.fill_diagonal(E, np.nan)
    return E


def cm_statistic(E_list, same):
    """Per patient: mean enrichment of same-CM pairs minus other pairs (among labels with CM membership)."""
    iu = np.triu_indices(same.shape[0], 1)
    s = same[iu]
    valid_pair = ~np.isnan(s)
    d = []
    for E in E_list:
        e = E[iu]
        m = valid_pair & ~np.isnan(e)
        a, b = e[m & (s == 1)], e[m & (s == 0)]
        d.append(a.mean() - b.mean() if len(a) >= 2 and len(b) >= 2 else np.nan)
    return np.array(d)


def same_cm_matrix(member):
    """member: labels x CM boolean (rows without any CM -> NaN rows/cols)."""
    M = member.astype(float)
    S = (M @ M.T > 0).astype(float)
    none = member.sum(1) == 0
    S[none, :] = np.nan
    S[:, none] = np.nan
    return S


def cm_statistic_strat(E_list, same, class8):
    """As cm_statistic but within strata of the pair's (class, class) combination; strata weighted by same-CM pairs."""
    n = same.shape[0]
    iu = np.triu_indices(n, 1)
    s = same[iu]
    key = np.array(['|'.join(sorted((class8[i], class8[j]))) for i, j in zip(*iu)])
    strata = [np.where(key == k)[0] for k in np.unique(key)]
    d = []
    for E in E_list:
        e = E[iu]
        m = ~np.isnan(s) & ~np.isnan(e)
        num = den = 0.0
        for ix in strata:
            mm = m[ix]
            a, b = e[ix][mm & (s[ix] == 1)], e[ix][mm & (s[ix] == 0)]
            if len(a) >= 1 and len(b) >= 1:
                num += len(a) * (a.mean() - b.mean())
                den += len(a)
        d.append(num / den if den >= 2 else np.nan)
    return np.array(d)


def cm_test(E_list, member, class8, n_perm=10000, seed=SEED, strat=False):
    stat = (lambda S: cm_statistic_strat(E_list, S, class8)) if strat else (lambda S: cm_statistic(E_list, S))
    S = same_cm_matrix(member)
    d = stat(S)
    obs = np.nanmedian(d)
    rng = np.random.default_rng(seed)
    has = member.sum(1) > 0
    null = np.empty(n_perm)
    for i in range(n_perm):
        P = member.copy()
        for c in np.unique(class8[has]):
            j = np.where(has & (class8 == c))[0]
            P[j] = member[rng.permutation(j)]
        null[i] = np.nanmedian(stat(same_cm_matrix(P)))
    p = (1 + np.sum(null >= obs)) / (n_perm + 1)
    return dict(stat=float(obs), p=float(p), n_patients=int(np.sum(~np.isnan(d))),
                frac_positive=float(np.nanmean(d > 0)), null_mean=float(np.nanmean(null)), stratified=bool(strat)), d
