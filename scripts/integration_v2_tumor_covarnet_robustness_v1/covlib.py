"""Shared helpers for the tumour-inclusive CoVarNet robustness run."""
import os, numpy as np, pandas as pd

def read_W(d):
    return pd.read_csv(os.path.join(d, 'W.tsv'), sep='\t', index_col=0)

def cosine(A, B):
    """columns of A vs columns of B over shared rows"""
    s = [n for n in A.index if n in B.index]
    a, b = A.loc[s].to_numpy(float), B.loc[s].to_numpy(float)
    a = a / np.where(np.linalg.norm(a, axis=0) == 0, 1, np.linalg.norm(a, axis=0)); b = b / np.where(np.linalg.norm(b, axis=0) == 0, 1, np.linalg.norm(b, axis=0))
    return pd.DataFrame(a.T @ b, index=A.columns, columns=B.columns)

def top_overlap(A, B, match, n=15):
    return pd.Series({c: len(set(A[c].nlargest(n).index) & set(B[match[c]].nlargest(n).index)) for c in A.columns})

def is_mal(index):
    return np.array([str(x).startswith('Mal_') for x in index])

def mal_share(W):
    m = is_mal(W.index); return W[m].sum(0) / W.sum(0)

def mixing(W):
    """Mean, over malignant nodes, of the TME share of the modules the node belongs to.
    P = row-normalised W (a node's membership over modules). Module k has TME share t_k = sum_TME P_ik / sum_all P_ik.
    exposure_i = sum_k P_ik * t_k. 0 = malignant nodes sit only in purely malignant modules."""
    m = is_mal(W.index); P = W.div(W.sum(1).replace(0, np.nan), axis=0).fillna(0)
    t = P[~m].sum(0) / P.sum(0).replace(0, np.nan)
    return float((P[m] * t).sum(1).mean())

def cross_edges(path):
    if not os.path.exists(path): return np.nan, np.nan, np.nan
    e = pd.read_csv(path, sep='\t')
    if len(e) == 0: return 0, 0, 0
    a, b = e.majorCluster1 == 'Malignant', e.majorCluster2 == 'Malignant'
    return int((a ^ b).sum()), int((a & b).sum()), int(len(e))

def paper_rule(v):
    """rank rule of the 2026-11-15 export: a local peak preceded by two consecutive increases; highest such peak. v indexed by K=2..20"""
    v = np.asarray(v, float); i = np.arange(2, len(v) - 1)
    el = i[(v[i - 2] < v[i - 1]) & (v[i - 1] < v[i]) & (v[i] > v[i + 1])]
    return (int(el[np.argmax(v[el])]) + 2 if len(el) else None), [int(x) + 2 for x in el]

def comember(W):
    """Malignant x TME co-membership: sum_k P_ik * P_jk with P the row-normalised W. High when two nodes load on the same modules."""
    m = is_mal(W.index); P = W.div(W.sum(1).replace(0, np.nan), axis=0).fillna(0)
    return P[m] @ P[~m].T
