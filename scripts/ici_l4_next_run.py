"""Reference functions for corrected secondary analysis. No production I/O."""
import numpy as np
from scipy.optimize import linear_sum_assignment

SOURCES = ("GSE236581", "GSE241934", "GSE246613", "GSE286827")


def w_cosine_match(W_ref, W_cmp):
    """CoVarNet only. Zero for absent selected nodes, never for unmeasured data."""
    keys = W_ref.index.union(W_cmp.index)
    matrices = []
    for w in (W_ref, W_cmp):
        if not w.index.is_unique or not w.columns.is_unique or w.empty:
            raise ValueError("invalid axes")
        a = w.reindex(keys, fill_value=0).to_numpy(dtype=float)
        scale = np.linalg.norm(a, axis=0)
        if not np.isfinite(a).all() or (a < 0).any() or (scale == 0).any():
            raise ValueError("invalid CoVarNet weights")
        matrices.append(a / scale)
    similarity = matrices[0].T @ matrices[1]
    i, j = linear_sum_assignment(-similarity)
    matches = {W_ref.columns[x]: (W_cmp.columns[y], float(similarity[x, y]))
               for x, y in zip(i, j)}
    return matches, float(similarity[i, j].sum() / max(similarity.shape))


def aligned_oof(a, b, c):
    ab, ac, bc = [w_cosine_match(x, y)[0] for x, y in ((a,b),(a,c),(b,c))]
    if not (a.shape[1] == b.shape[1] == c.shape[1]):
        return []
    return [m for m in ab if bc[ab[m][0]][0] == ac[m][0]
            and min(ab[m][1], ac[m][1], bc[ab[m][0]][1]) >= .90]


def core3_status(scores):
    """Mapping of scheduled job IDs to MCP cosine. Valid no-match is 0."""
    groups = [[f"3v_draw{i:02d}" for i in range(1,11)],
              [f"3v_seed{i}" for i in range(1,4)],
              ["3v_loso_minus_" + s for s in SOURCES]]
    for group in groups:
        if any(k not in scores or scores[k] is None or not (0 <= scores[k] <= 1+1e-10)
               for k in group):
            return "incomplete"
    if sum(scores[k] >= .80 for k in groups[0]) < 8:
        return "unstable"
    return "pass" if all(scores[k] >= .80 for k in groups[1]+groups[2]) else "unstable"


def joint_bh(p_perm, p_gene):
    """Intersection-union test per MCP. Include every planned row in the family."""
    p = np.maximum(np.asarray(p_perm, float), np.asarray(p_gene, float))
    if p.ndim != 1 or not len(p) or np.shape(p_perm) != np.shape(p_gene):
        raise ValueError("expected two equal nonempty vectors")
    missing = ~np.isfinite(p)
    if any(((np.asarray(x) < 0) | (np.asarray(x) > 1)).any() for x in (p_perm,p_gene)):
        raise ValueError("invalid p")
    p[missing] = 1
    order = np.argsort(p)
    q = np.empty_like(p)
    q[order] = np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]
    q[missing] = np.nan
    return q


def clinical_label(method, status, gate, q_perm, q_gene=None):
    """For primary rows only, after all corrected structural checks."""
    if status != "evaluable_multi_source":
        return "descriptive"
    expected = {"CoVarNet":"robust_candidate", "DIALOGUE":"robust_candidate",
                "Legacy_Fixed":"pre_registered_fixed_candidate"}
    if method not in expected or gate != expected[method]:
        return "exploratory"
    required = [q_perm] if method == "CoVarNet" else [q_perm,q_gene]
    if any(x is None or not (0 <= x <= 1) for x in required):
        return "incomplete"
    return "associated" if max(required) < .05 else "no_support"


def raw_cd8(units, seed=20261225):
    """One row per qualified unit with raw score. No patient data returned."""
    d = units.loc[np.isfinite(units.score) & units.phase_harmonised.isin(["pre","post"])]
    if d[["source","pat_uid"]].isna().any().any():
        raise ValueError("missing key")
    means = d.groupby(["source","pat_uid","phase_harmonised"], observed=True).score.mean()
    pairs = means.unstack().reindex(columns=["pre","post"]).dropna()
    delta = pairs.post-pairs.pre
    by = delta.groupby(level=0)
    effects = by.mean()
    if len(effects) < 2:
        raise ValueError("insufficient sources")
    weighted = (delta / by.transform("size") / len(effects)).to_numpy()
    obs = weighted.sum()
    rng = np.random.default_rng(seed)
    perm = (rng.choice([-1,1], size=(10000,len(delta))) * weighted).sum(axis=1)
    return {"n":len(delta), "counts":by.size().to_dict(), "effects":effects.to_dict(),
            "equal_source_delta":float(obs),
            "p_sign_flip":float((1+(abs(perm)>=abs(obs)).sum())/10001),
            "leave_one_out":{s:float(effects.drop(s).mean()) for s in effects.index}}
