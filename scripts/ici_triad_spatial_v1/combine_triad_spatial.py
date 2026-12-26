"""Combine ICI triad spatial proximity panels: per-panel & cross-panel maxT + pre-registered verdicts.

Strictly follows docs/ICI_TRIAD_SPATIAL_PROXIMITY_PREREG_20261226.md §3.3 and §4.
usage: python combine_triad_spatial.py RUN_DIR PANEL [PANEL ...]
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import triad_spatial_lib as L  # noqa: E402

PRIMARY_TESTS = [
    "E1_CD4_CXCL13__CD8_Tex",
    "E2_CD8_Tex__Mye_CXCL9",
    "E3_CD4_CXCL13__Mye_CXCL9",
    "T3_Triad_CD4_anchor",
]


def main() -> int:
    base = Path(sys.argv[1])
    panels = sys.argv[2:]
    out = base / "combined"
    out.mkdir(parents=True, exist_ok=True)

    sum_dfs, ln_dfs, gr_dfs = [], [], []
    pooled_data: dict[tuple[str, str, str, str], tuple[float, np.ndarray]] = {}

    for p in panels:
        d = base / p
        if (d / "summary.tsv").exists():
            sum_dfs.append(pd.read_csv(d / "summary.tsv", sep="\t"))
        if (d / "lineage_controls_summary.tsv").exists():
            ln_dfs.append(pd.read_csv(d / "lineage_controls_summary.tsv", sep="\t"))
        if (d / "grid200_summary.tsv").exists():
            gr_dfs.append(pd.read_csv(d / "grid200_summary.tsv", sep="\t"))
        npz = d / "pooled_null.npz"
        if npz.exists():
            z = np.load(npz, allow_pickle=False)
            for k, o, nl in zip(z["keys"], z["obs"], z["null"]):
                tname, sc, mode = str(k).split("|")
                pooled_data[(p, tname, sc, mode)] = (float(o), nl)

    T = pd.concat(sum_dfs, ignore_index=True) if sum_dfs else pd.DataFrame()
    LN = pd.concat(ln_dfs, ignore_index=True) if ln_dfs else pd.DataFrame()
    GR = pd.concat(gr_dfs, ignore_index=True) if gr_dfs else pd.DataFrame()

    # Compute per-panel maxT (primary, G-40) and cross-panel maxT (secondary) over the 4 primary tests
    # at each (scale, mode)
    mt_panel_rows, mt_global_rows = [], []
    for sc in ("r15", "r30", "ring15_50", "r50"):
        for mode in ("section", "tile200"):
            g_obs, g_null, g_lab = [], [], []
            for p in panels:
                p_obs, p_null, p_lab = [], [], []
                for tname in PRIMARY_TESTS:
                    key = (p, tname, sc, mode)
                    if key in pooled_data:
                        o, nl = pooled_data[key]
                        p_obs.append(o); p_null.append(nl); p_lab.append(f"{p}|{tname}|{sc}|{mode}")
                        g_obs.append(o); g_null.append(nl); g_lab.append(f"{p}|{tname}|{sc}|{mode}")
                if p_obs:
                    df_p = L.maxt(p_obs, p_null, p_lab)
                    df_p["scope"] = "per_panel"
                    df_p["panel"] = p
                    df_p["scale"] = sc
                    df_p["mode"] = mode
                    mt_panel_rows.append(df_p)
            if g_obs:
                df_g = L.maxt(g_obs, g_null, g_lab)
                df_g["scope"] = "cross_panel"
                df_g["scale"] = sc
                df_g["mode"] = mode
                mt_global_rows.append(df_g)

    MT_P = pd.concat(mt_panel_rows, ignore_index=True) if mt_panel_rows else pd.DataFrame()
    MT_G = pd.concat(mt_global_rows, ignore_index=True) if mt_global_rows else pd.DataFrame()
    mp_panel = dict(zip(MT_P["test"], MT_P["maxT_p"])) if len(MT_P) else {}
    mp_global = dict(zip(MT_G["test"], MT_G["maxT_p"])) if len(MT_G) else {}
    fq_panel = dict(zip(MT_P["test"], MT_P["family_null_q95"])) if len(MT_P) else {}

    if len(T):
        kseries = T["panel"] + "|" + T["test"] + "|" + T["scale"] + "|" + T["mode"]
        T["maxT_p_panel"] = kseries.map(mp_panel)
        T["maxT_p_global"] = kseries.map(mp_global)
        T["panel_maxT_q95"] = kseries.map(fq_panel)

        # Evaluate the 4 pre-registered criteria (§4.1) on every row of the primary family
        def eval_row(r):
            c1 = bool(r["units"] >= 3)
            c2 = bool(np.isfinite(r["median_log2_enrich"]) and r["median_log2_enrich"] > 0 and r["frac_units_positive"] >= 0.60)
            p_use = r["maxT_p_panel"] if np.isfinite(r["maxT_p_panel"]) else r["pooled_p_unadj"]
            c3 = bool(np.isfinite(p_use) and p_use < 0.05)
            bcg = r["beats_ctrl_gene"]
            c4 = bool(pd.notna(bcg) and (bcg == True or str(bcg).lower() == "true"))
            return pd.Series(
                dict(c1_units=c1, c2_dir=c2, c3_maxT=c3, c4_g43_gene=c4, pass_all4=(c1 and c2 and c3 and c4))
            )

        T = pd.concat([T, T.apply(eval_row, axis=1)], axis=1)
        T.round(5).to_csv(out / "panel_summary_all.tsv", sep="\t", index=False)

    # Pre-registered Level A/B/C/D verdicts (§4.2) for each primary test
    verdicts = []
    if len(T):
        for tname in PRIMARY_TESTS:
            sub = T[T["test"] == tname]
            n_sec30 = int(sub[(sub["scale"] == "r30") & (sub["mode"] == "section") & (sub["pass_all4"])]["panel"].nunique())
            n_t200_30 = int(sub[(sub["scale"] == "r30") & (sub["mode"] == "tile200") & (sub["pass_all4"])]["panel"].nunique())
            n_ring_sec = int(sub[(sub["scale"] == "ring15_50") & (sub["mode"] == "section") & (sub["pass_all4"])]["panel"].nunique())
            n_ring_t200 = int(sub[(sub["scale"] == "ring15_50") & (sub["mode"] == "tile200") & (sub["pass_all4"])]["panel"].nunique())
            n_r15_sec = int(sub[(sub["scale"] == "r15") & (sub["mode"] == "section") & (sub["pass_all4"])]["panel"].nunique())
            n_r15_t200 = int(sub[(sub["scale"] == "r15") & (sub["mode"] == "tile200") & (sub["pass_all4"])]["panel"].nunique())
            if n_sec30 >= 2 and n_t200_30 >= 2 and n_ring_sec >= 2:
                level = "Level_A_single_platform_local_contact_niche"
            elif n_sec30 >= 2:
                level = "Level_B_regional_colocalized_microdomain"
            elif n_sec30 == 1:
                level = "Level_C_single_panel_partial"
            else:
                level = "Level_D_not_supported"
            verdicts.append(
                dict(
                    test=tname,
                    platform="Xenium_Prime_5K_only",
                    panels_tested=len(panels),
                    pass_r30_section=n_sec30,
                    pass_r30_tile200=n_t200_30,
                    pass_ring15_50_section=n_ring_sec,
                    pass_ring15_50_tile200=n_ring_t200,
                    pass_r15_section=n_r15_sec,
                    pass_r15_tile200=n_r15_t200,
                    verdict=level,
                )
            )
    V = pd.DataFrame(verdicts)
    V.to_csv(out / "verdicts_primary.tsv", sep="\t", index=False)
    if len(MT_P):
        MT_P.round(5).to_csv(out / "maxT_per_panel.tsv", sep="\t", index=False)
    if len(MT_G):
        MT_G.round(5).to_csv(out / "maxT_cross_panel.tsv", sep="\t", index=False)
    if len(LN):
        LN.round(5).to_csv(out / "lineage_controls_all.tsv", sep="\t", index=False)
    if len(GR):
        GR.round(5).to_csv(out / "grid200_all.tsv", sep="\t", index=False)

    (out / "complete.json").write_text(
        json.dumps(dict(panels=panels, platform_cap="single_platform_Xenium_Prime_5K", verdicts=verdicts), indent=2)
    )
    print("=== PRIMARY VERDICTS ===")
    print(V.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
