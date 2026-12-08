"""Measurability gate: panel-restricted, depth-matched, source-grouped cross-validation."""
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.linear_model import SGDClassifier
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import MaxAbsScaler

SEED = 20261208
THRESH = 0.60
MIN_CELLS, MIN_SOURCES = 100, 3
PARENCHYMAL = {'Malignant', 'Epithelial_nonmalignant', 'Melanocytic_nonmalignant'}


def thin(X, depth, min_tx, rng):
    """Binomial thinning of each row to a target drawn from the panel depth distribution."""
    X = X.tocsr().astype(np.int64)
    tot = np.asarray(X.sum(1)).ravel()
    pool = depth[depth >= min_tx]
    target = rng.choice(pool, size=X.shape[0], replace=True)
    p = np.minimum(1.0, target / np.maximum(tot, 1))
    prow = np.repeat(p, np.diff(X.indptr))
    Y = X.copy()
    Y.data = rng.binomial(X.data, prow)
    Y.eliminate_zeros()
    return Y, target, tot


def normalise(X):
    tot = np.asarray(X.sum(1)).ravel()
    Y = sp.diags(1000.0 / np.maximum(tot, 1)) @ X.astype(np.float64)
    Y = Y.tocsr()
    Y.data = np.log1p(Y.data)
    return Y


def cv_predict(X, y, groups, threads=4, n_splits=5):
    pred = np.empty(len(y), dtype=object)
    for tr, te in GroupKFold(n_splits).split(X, y, groups):
        sc = MaxAbsScaler().fit(X[tr])
        clf = SGDClassifier(loss='log_loss', alpha=1e-4, class_weight='balanced', max_iter=30, tol=None,
                            random_state=SEED, n_jobs=threads)
        clf.fit(sc.transform(X[tr]), y[tr])
        pred[te] = clf.predict(sc.transform(X[te]))
    return pred


def metrics(y, pred, source):
    rows = []
    for lab in sorted(set(y)):
        t = y == lab
        tp = int((t & (pred == lab)).sum())
        n, npred = int(t.sum()), int((pred == lab).sum())
        ns = int(pd.Series(source[t]).nunique())
        rec = tp / n if n else np.nan
        prec = tp / npred if npred else 0.0
        evaluable = n >= MIN_CELLS and ns >= MIN_SOURCES
        rows.append(dict(label=lab, n_cells=n, n_sources=ns, n_predicted=npred, recall=rec, precision=prec,
                         evaluable=evaluable, passes=bool(evaluable and rec >= THRESH and prec >= THRESH)))
    return pd.DataFrame(rows)


def run_gate(X, obs, threads=4, log=print):
    """Rounds 1-3 with the frozen collapse rule. obs needs label, class8, class5, source."""
    y = obs.label.to_numpy().astype(object).copy()
    c8, c5, src = obs.class8.to_numpy(), obs.class5.to_numpy(), obs.source.to_numpy()
    base = y.copy()
    out, conf1 = {}, None
    for rnd in (1, 2, 3):
        pred = cv_predict(X, y, src, threads)
        m = metrics(y, pred, src)
        m.insert(0, 'round', rnd)
        out[rnd] = m
        if rnd == 1:
            conf1 = pd.crosstab(pd.Series(y, name='true'), pd.Series(pred, name='predicted'))
        log(f'round {rnd}: {int(m.passes.sum())}/{len(m)} labels pass')
        fail = set(m.label[~m.passes])
        movable = [l for l in fail if not (set(base[y == l]) <= PARENCHYMAL)]
        if not movable or rnd == 3:
            break
        for l in movable:
            idx = y == l
            parent = c8[idx] if rnd == 1 else c5[idx]
            y[idx] = np.array([f'{p}_other' for p in parent], dtype=object)
    final = out[max(out)].copy()
    final['status'] = np.where(final.passes, 'usable', 'not_measurable')
    members = pd.DataFrame({'final_label': y, 'r4_label': base}).drop_duplicates().sort_values(['final_label', 'r4_label'])
    return out, conf1, final, members
