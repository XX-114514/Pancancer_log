from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

for group, cl, genes in [
    (
        "EC",
        [4, 7, 10, 5, 6],
        "ESM1 KDR ANGPT2 PGF GJA5 DLL4 CXCR4 FLT1 PLVAP CA2 HES5 ACKR1 VWF",
    ),
    ("FibMural", [0, 1, 7, 12], "POSTN COL11A1 CTHRC1 FAP RGS5 PDGFRB ACTA2 MCAM"),
]:
    d = Path("../atlas31_l3_identity_v12") / group
    obs = pd.read_pickle(d / "obs.pkl")
    z = pd.read_pickle(d / "v12_named_private.pkl")
    assert np.array_equal(z.row, np.load(d / "rows.npy")) and len(z) == len(obs)
    g = list(np.load(d / "marker_genes.npy"))
    j = [g.index(a) for a in genes.split() if a in g]
    mm = np.load(d / "marker_measured.npz")
    ok = (
        pd.DataFrame(mm["measured"], index=mm["units"], columns=g)
        .loc[obs.unit.values]
        .values[:, j]
    )
    x = sp.load_npz(d / "counts_markers.npz").tocsr()[:, j].toarray().astype(float)
    x[~ok] = np.nan
    v = pd.DataFrame(
        np.log1p(x * 1e4 / obs.umi.values[:, None]), columns=np.array(g)[j]
    )
    print(group, "full annotation, mean log1p CP10K")
    print(v.groupby(z.l3_cluster.values).mean().loc[cl].round(3).to_string())
    print("percent detected")
    print(
        ((v > 0).where(v.notna()).groupby(z.l3_cluster.values).mean().loc[cl] * 100)
        .round(2)
        .to_string()
    )
