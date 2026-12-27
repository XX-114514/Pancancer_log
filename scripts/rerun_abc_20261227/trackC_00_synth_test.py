#!/usr/bin/env python3
"""Pre-execution synthetic calibration test for Track C (Primary/Met perm, Cox perm, LIANA+ smoke, G-44 ECM)."""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import re
import warnings
import numpy as np
import pandas as pd
import anndata as ad
import liana as li
from statsmodels.duration.hazard_regression import PHReg

warnings.filterwarnings("ignore")

ECM_PAT = re.compile(r"^(COL\d|FN1$|LAMA|LAMB|LAMC|THBS|TNC$|POSTN$|VCAN$|HSPG2$|AGRN$|NID\d|FBN\d|COMP$|SPP1$)")
STROMAL_LINEAGES = {"FibMural", "EC"}


def is_ecm_non_stromal(ligand, sender_lineage):
    lig_parts = re.split(r"[_\+:]", str(ligand))
    is_ecm = any(bool(ECM_PAT.match(g)) for g in lig_parts)
    return bool(is_ecm and (sender_lineage not in STROMAL_LINEAGES))


def test_g44_ecm():
    assert is_ecm_non_stromal("COL1A1", "CD8T") is True
    assert is_ecm_non_stromal("FN1", "MonoMac") is True
    assert is_ecm_non_stromal("COL1A1", "FibMural") is False
    assert is_ecm_non_stromal("CXCL9", "MonoMac") is False
    print("[SYNTH C1] G-44 ECM non-stromal flagging PASSED.")


def test_cox_perm():
    rng = np.random.default_rng(20261227)
    # Planted protective HR ~ exp(-0.6) ~ 0.55 across 3 strata
    n = 300
    strata = np.repeat([0, 1, 2], 100)
    x = rng.normal(0, 1, n)
    rate = np.exp(-0.6 * x + 0.3 * strata)
    t_ev = rng.exponential(1.0 / rate)
    t_c = rng.exponential(1.5, n)
    time_obs = np.minimum(t_ev, t_c)
    ev = (t_ev <= t_c).astype(int)
    fit = PHReg(time_obs, x[:, None], status=ev, strata=strata).fit()
    b_obs = float(fit.params[0])
    # Within-strata permutation
    sgrps = [np.where(strata == s)[0] for s in (0, 1, 2)]
    ge = 0
    for _ in range(99):
        xp = x.copy()
        for sg in sgrps:
            xp[sg] = rng.permutation(xp[sg])
        bp = float(PHReg(time_obs, xp[:, None], status=ev, strata=strata).fit().params[0])
        if abs(bp) >= abs(b_obs):
            ge += 1
    p_perm = (ge + 1) / 100.0
    print(f"[SYNTH C2] Cox planted beta=-0.60, est={b_obs:.3f}, p_perm={p_perm:.3f}")
    assert -1.0 < b_obs < -0.25 and p_perm <= 0.05


def test_liana_smoke():
    rng = np.random.default_rng(20261227)
    # Build small synthetic AnnData with known consensus LR genes
    res_df = li.rs.select_resource("consensus")
    res_genes = sorted(set(res_df["ligand"].str.split("_").explode()) | set(res_df["receptor"].str.split("_").explode()))
    genes = list(dict.fromkeys([
        "CXCL9", "CXCL10", "CXCR3", "CD40LG", "CD40", "CCL19", "CCR7",
        "VEGFA", "KDR", "FLT1", "COL1A1", "ITGA1", "ITGB1", "CD44", "SPP1",
        "PDCD1", "CD274", "LGALS9", "HAVCR2", "ICAM1", "ITGAL", "ITGB2",
        "IFNG", "IFNGR1", "IFNGR2", "TNF", "TNFRSF1A", "TGFB1", "TGFBR1", "TGFBR2"
    ] + res_genes[:120]))
    n_cells = 120
    X = rng.poisson(0.5, size=(n_cells, len(genes))).astype(np.float32)
    labels = np.repeat(["CD4T_Tph", "Mye_CXCL9", "CD8T_Tex"], 40)
    # Plant strong CXCL9 -> CXCR3 (Mye_CXCL9 -> CD8T_Tex) and CD40LG -> CD40 (CD4T_Tph -> Mye_CXCL9)
    X[40:80, genes.index("CXCL9")] += 20
    X[80:120, genes.index("CXCR3")] += 20
    X[0:40, genes.index("CD40LG")] += 20
    X[40:80, genes.index("CD40")] += 20
    X = np.log1p(X * 100.0 / np.maximum(1.0, X.sum(axis=1, keepdims=True)))
    adata = ad.AnnData(X=X, obs=pd.DataFrame({"cluster_node": pd.Categorical(labels)}), var=pd.DataFrame(index=genes))
    li.mt.rank_aggregate(adata, groupby="cluster_node", resource_name="consensus", expr_prop=0.1, use_raw=False, verbose=False, n_perms=20)
    res = adata.uns["liana_res"]
    print(f"[SYNTH C3] LIANA+ rank_aggregate smoke rows={len(res)}, top3={list(zip(res['source'].head(3), res['target'].head(3), res['ligand_complex'].head(3), res['receptor_complex'].head(3)))}")
    assert len(res) > 0 and "magnitude_rank" in res.columns


if __name__ == "__main__":
    test_g44_ecm()
    test_cox_perm()
    test_liana_smoke()
    print("ALL TRACK C SYNTHETIC TESTS PASSED.")
