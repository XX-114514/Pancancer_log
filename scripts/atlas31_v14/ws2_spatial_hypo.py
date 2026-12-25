"""Track 2B: the HYPO two-step test, shared tissue gradient first, then residual local enrichment
inside matched strata. Per docs/ATLAS31_V14_WS2_SPATIAL_PANPAIRS_PREREG_20261224.md section 4.

The two proxy halves are mutually exclusive across imaging platforms (HILPDA/SPP1 are off every
Xenium 5K panel held locally, CA9/BNIP3 off every CosMx panel), so each platform gets its own
proxy pair and the two are never pooled.

usage: ws2_spatial_hypo.py S0_DIR ANNOT_DIR H5AD PANEL OUT_DIR
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ws2_spatial_lib as L  # noqa: E402

S0, ANNOT, H5, PANEL, OUT = sys.argv[1:6]
OUT = Path(OUT); OUT.mkdir(parents=True, exist_ok=True)
PLAT = L.panel_platform(PANEL)
rng = np.random.default_rng(20261224)
usable, gate = L.load_usable(S0, PANEL)
m, row = L.load_cells(ANNOT, usable)
pos, found = L.read_positivity(H5, L.ALL_TARGETS, rows=row)
cpos, cgenes = L.read_random_positivity(H5, 400, 20261224, rows=row)
cgenes = np.array(cgenes)

xy = m[["x", "y"]].to_numpy()
broad = m.broad.to_numpy()
pred = m.pred.to_numpy()
sec_of = m.block.to_numpy()          # (section x patient) block, see load_cells
unit_of = m.patient.to_numpy()

mye_main, mye_aux = L.HYPO_MYE[PLAT]
fib_main, fib_aux = L.HYPO_FIB[PLAT]
MYE = {"main": L.combo(pos, found, mye_main), "aux": L.combo(pos, found, mye_aux)}
FIB = {"main": L.combo(pos, found, fib_main), "aux": L.combo(pos, found, fib_aux)}
hypo_core, core_used = L.programme_score(pos, found, L.HYPO_CORE, k=2)
vessel = L.combo(pos, found, L.VESSEL, how="or")
epcam = L.combo(pos, found, L.EPI_GATE)
ker2, ker_used = L.programme_score(pos, found, L.KERATIN, k=2)
step1_possible = hypo_core is not None and len(core_used) >= 3 and "Malignant" in usable

receipt = dict(panel=PANEL, platform=PLAT, cells=int(len(m)), units=int(m.patient.nunique()),
               sections=int(m.section.nunique()), blocks=int(m.block.nunique()),
               mye_main=list(mye_main) if MYE["main"] is not None else None,
               mye_aux=list(mye_aux) if MYE["aux"] is not None else None,
               fib_main=list(fib_main) if FIB["main"] is not None else None,
               fib_aux=list(fib_aux) if FIB["aux"] is not None else None,
               hypo_core_used=core_used, keratin_used=ker_used,
               epcam_on_panel=epcam is not None, vessel_on_panel=vessel is not None,
               malignant_measurable="Malignant" in usable, step1_possible=bool(step1_possible),
               usable_classes=sorted(usable), not_measurable=sorted(set(gate.label) - usable))
print(json.dumps(receipt, ensure_ascii=False), flush=True)

# epithelial spillover removal, three levels, all reported (prereg 4 header)
epi_mask = np.isin(pred, [c for c in ("Malignant", "Epithelial_nonmalignant") if c in usable])
GATES = {"raw": np.ones(len(m), bool)}
if epcam is not None:
    g = ~epcam
    if ker2 is not None and len(ker_used) >= 2:
        g = g & ~ker2
    GATES["epcam_krt" if (ker2 is not None and len(ker_used) >= 2) else "epcam"] = g
if epi_mask.any():
    near_epi = np.zeros(len(m), bool)
    for sec in pd.unique(sec_of):
        i = np.flatnonzero(sec_of == sec)
        e = epi_mask[i]
        if e.sum():
            near_epi[i] = cKDTree(xy[i][e]).query(xy[i], k=1)[0] < 15.0
    GATES["epi_distance"] = ~near_epi

step1_rows, step2_rows, ctrl_rows, nulls = [], [], [], {}
s1_ctrl_rows, grad_ctrl_sel = [], {}
for gname, gate_mask in GATES.items():
    for mk, fk in (("main", "main"), ("main", "aux"), ("aux", "main")):
        if MYE[mk] is None or FIB[fk] is None:
            continue
        tag = f"{gname}|mye_{mk}|fib_{fk}"
        a_all = (broad == "Mono_Mac") & MYE[mk] & gate_mask
        poolf = (pred == "Str_CAF_matrix") & gate_mask
        b_all = poolf & FIB[fk]
        per_unit = {r: {} for r in L.RADII}
        codes_by_block = {}          # the control loop below must reuse each block's OWN strata
        for sec in pd.unique(sec_of):
            i = np.flatnonzero(sec_of == sec)
            d_xy = xy[i]
            a, b, pf = a_all[i], b_all[i], poolf[i]
            unit = str(unit_of[i][0])

            # ---- step 1: shared gradient (both lineages against the same two gradients)
            if step1_possible and gname == "raw" and (mk, fk) == ("main", "main"):
                vm = (broad[i] == "EC") & vessel[i] if vessel is not None else np.zeros(len(i), bool)
                dist = L.vessel_distance(d_xy, vm)
                bins = L.bin_index(dist)
                mal = pred[i] == "Malignant"
                local = L.local_hypoxia(d_xy, mal, hypo_core[i])
                for side, flag, lin, g_flag, g_lin in (
                        ("myeloid", a_all[i], broad[i] == "Mono_Mac", a_all, broad == "Mono_Mac"),
                        ("fibroblast", b_all[i], pf, b_all, poolf)):
                    if side not in grad_ctrl_sel:
                        # matched on the GLOBAL lineage mask: cpos spans every cell, so a
                        # block-local mask here raises on the very first block
                        tgt = float(g_flag[g_lin].mean()) if g_lin.sum() else np.nan
                        grad_ctrl_sel[side] = L.control_genes(cpos, cgenes, g_lin, tgt,
                                                              n=L.N_CTRL)[0]
                    for gradname, gbins in (("vessel_distance", bins),
                                            ("independent_hypoxia", L.hypoxia_strata(local)[0])):
                        r1 = L.gradient_step1(flag, gbins, lin, L.NPERM_GRAD, rng)
                        if r1 is None:
                            continue
                        step1_rows.append(dict(gate=gname, side=side, gradient=gradname,
                                               block=str(sec), unit=unit, cells=r1["cells"],
                                               bins=r1["bins"], rho=r1["rho"], p_block=r1["p"],
                                               nperm=r1["nperm"]))
                        for cd in L.gradient_controls(cpos[i], cgenes, grad_ctrl_sel[side], lin,
                                                      gbins, L.NPERM_CTRL, rng):
                            cd.update(side=side, gradient=gradname, block=str(sec), unit=unit)
                            s1_ctrl_rows.append(cd)

            # ---- step 2: residual enrichment inside matched strata
            vm = (broad[i] == "EC") & vessel[i] if vessel is not None else np.zeros(len(i), bool)
            bins = L.bin_index(L.vessel_distance(d_xy, vm))
            if "Malignant" in usable:
                mal = pred[i] == "Malignant"
                grid = L.grid_id(d_xy[:, 0], d_xy[:, 1], L.GRID_MAIN)
                gids, inv = np.unique(grid, return_inverse=True)
                frac = (np.bincount(inv, weights=mal.astype(float), minlength=len(gids))
                        / np.maximum(np.bincount(inv, minlength=len(gids)), 1))
                comp = np.where(frac[inv] >= .5, 1, np.where(frac[inv] <= .2, 0, -1))
            else:
                comp = np.zeros(len(i), int)
            dens = L.tertile(np.asarray([len(v) for v in cKDTree(d_xy).query_ball_point(d_xy, 50.0)],
                                        float))
            # the same independent gradient step 1 tests, so step 2 is genuinely conditional
            hyp, hyp_levels = L.hypoxia_strata(
                L.local_hypoxia(d_xy, pred[i] == "Malignant", hypo_core[i] if hypo_core is not None else None))
            # R2 ladder: rung chosen by cell counts alone, and reported for every test
            rung, codes, n_test = L.choose_rung(bins, comp, dens, hyp, a, b, pf)
            codes_by_block[sec] = codes
            for r in L.RADII:
                res = L.stratified_step2(d_xy, a, b, pf, codes, r, L.NPERM, rng)
                if res is None:
                    step2_rows.append(dict(proxy=tag, gate=gname, mye=mk, fib=fk, radius=float(r),
                                           block=str(sec), unit=unit, a_cells=int(a.sum()),
                                           b_cells=int(b.sum()), b_lineage=int(pf.sum()),
                                           rung=rung, hypo_levels=hyp_levels, testable_strata=n_test, strata=0,
                                           log2_enrich=np.nan, p_block=np.nan,
                                           nperm=L.NPERM, status="no_testable_stratum"))
                    continue
                step2_rows.append(dict(proxy=tag, gate=gname, mye=mk, fib=fk, radius=float(r),
                                       block=str(sec), unit=unit, a_cells=int(a.sum()),
                                       b_cells=int(b.sum()), b_lineage=int(pf.sum()),
                                       rung=rung, hypo_levels=hyp_levels, testable_strata=n_test,
                                       strata=res["strata"], log2_enrich=res["pooled_log2_enrich"],
                                       p_block=res["p"], nperm=res["nperm"], status="tested"))
                per_unit[r].setdefault(unit, []).append((res["pooled_log2_enrich"], res["null"]))
        for r in L.RADII:
            if len(per_unit[r]) >= 2:
                o = np.median([np.median([x for x, _ in v]) for v in per_unit[r].values()])
                nl = np.median(np.vstack([np.median(np.vstack([n for _, n in v]), 0)
                                          for v in per_unit[r].values()]), 0)
                nulls[(tag, r)] = (float(o), nl)

        # G-43 matched random markers at every radius, on the fibroblast pool
        if gname == "raw":
            target = float(FIB[fk][poolf].mean()) if poolf.sum() else np.nan
            sel, _ = L.control_genes(cpos, cgenes, poolf, target, n=L.N_CTRL)
            print(f"{tag} control target {target:.4f} matched {len(sel)}", flush=True)
            for sec in pd.unique(sec_of):
                if sec not in codes_by_block:
                    continue
                i = np.flatnonzero(sec_of == sec)
                rows = L.stratified_radius_controls(xy[i], a_all[i], poolf[i], cpos[i], cgenes,
                                                    sel, codes_by_block[sec], L.RADII,
                                                    L.NPERM_CTRL, rng, str(unit_of[i][0]), str(sec))
                for d in rows:
                    d.update(proxy=tag, gate=gname, mye=mk, fib=fk)
                ctrl_rows += rows

S1, S2, C = pd.DataFrame(step1_rows), pd.DataFrame(step2_rows), pd.DataFrame(ctrl_rows)
for name, df in (("step1_gradient.tsv", S1), ("step2_sections.tsv", S2), ("marker_controls.tsv", C)):
    df.round(5).to_csv(OUT / name, sep="\t", index=False)

# step 1 verdict: both sides must rise along the same gradient
SC = pd.DataFrame(s1_ctrl_rows)
if len(SC):
    SC.round(4).to_csv(OUT / "step1_controls.tsv", sep="\t", index=False)
s1v = []
if len(S1):
    for (side, grad), g in S1.groupby(["side", "gradient"]):
        per = g.groupby("unit").rho.median().dropna()
        # prereg 4.1: the side must also beat the matched random gene baseline. Gene level is the
        # main bar (95th percentile of each gene's own unit-median rho), as in P3.5 correction 9.
        cq95 = np.nan
        if len(SC):
            cs = SC[(SC.side == side) & (SC.gradient == grad)]
            if len(cs):
                cq95 = float(np.percentile(cs.groupby("gene").rho.median().dropna(), 95))
        s1v.append(dict(side=side, gradient=grad, units=int(len(per)),
                        control_genes=int(SC[(SC.side == side) & (SC.gradient == grad)]
                                          .gene.nunique()) if len(SC) else 0,
                        control_gene_q95=cq95,
                        beats_control_gene=bool(per.median() > cq95) if np.isfinite(cq95) else None,
                        median_rho=float(per.median()), units_positive=int((per > 0).sum()),
                        frac_units_positive=float((per > 0).mean()),
                        blocks_p05=int((g.p_block < .05).sum()), blocks=int(len(g)),
                        bins_min=int(g.bins.min()), nperm=int(g.nperm.max())))
pd.DataFrame(s1v).round(4).to_csv(OUT / "step1_verdict.tsv", sep="\t", index=False)

summ = []
if len(S2) and (S2.status == "tested").any():
    S2 = S2[S2.status == "tested"]
    for tag, g in S2.groupby("proxy"):
        c = C[C.proxy == tag] if len(C) else C
        t = L.summarise(g, c)
        t.insert(0, "proxy", tag)
        summ.append(t)
    pd.concat(summ, ignore_index=True).round(4).to_csv(OUT / "summary.tsv", sep="\t", index=False)

keys = sorted(nulls)
np.savez_compressed(OUT / "pooled_null.npz",
                    keys=np.array([f"2B|{a}|{b}" for a, b in keys]),
                    obs=np.array([nulls[k][0] for k in keys]),
                    null=np.vstack([nulls[k][1] for k in keys]) if keys else np.zeros((0, L.NPERM)))
receipt.update(gates=sorted(GATES), step1_rows=int(len(S1)), step2_rows=int(len(S2)),
               control_rows=int(len(C)), strata_ladder=list(L.STRATA_LADDER),
               rungs_used=sorted(S2.rung.dropna().unique().tolist()) if len(S2) else [])
(OUT / "complete.json").write_text(json.dumps(receipt, indent=1, ensure_ascii=False))
print("PASS ws2_spatial_hypo", PANEL, flush=True)
