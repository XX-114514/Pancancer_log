"""Track 2A: ISG diffuse response vs local immune field, with the type-I / type-II axes kept apart.
Per docs/ATLAS31_V14_WS2_SPATIAL_PANPAIRS_PREREG_20261224.md sections 3.1-3.5.

usage: ws2_spatial_isg.py S0_DIR ANNOT_DIR H5AD PANEL OUT_DIR
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ws2_spatial_lib as L  # noqa: E402

S0, ANNOT, H5, PANEL, OUT = sys.argv[1:6]
OUT = Path(OUT); OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261224)
usable, gate = L.load_usable(S0, PANEL)
m, row = L.load_cells(ANNOT, usable)
pos, found = L.read_positivity(H5, L.ALL_TARGETS, rows=row)
cpos, cgenes = L.read_random_positivity(H5, 400, 20261224, rows=row)
cgenes = np.array(cgenes)
unit_col = "patient"
print(json.dumps(dict(panel=PANEL, cells=int(len(m)), units=int(m[unit_col].nunique()),
                      sections=int(m.section.nunique()), blocks=int(m.block.nunique()),
                      targets_found=found,
                      control_pool=int(len(cgenes))), ensure_ascii=False), flush=True)

# programmes: at least 2 of the panel's measurable member genes (main), 1 (sensitivity)
PROG = {}
for name, genes in (("typeI", L.ISG_TYPE1), ("typeII", L.ISG_TYPE2), ("prolif", L.PROLIF)):
    for k in (2, 1):
        s, used = L.programme_score(pos, found, genes, k=k)
        if s is not None:
            PROG[f"{name}_k{k}"] = (s, used)
LIG = {g: pos[:, found.index(g)] for g in L.IFN_LIGANDS if g in found}
DESCRIPTIVE = {g: pos[:, found.index(g)] for g in L.ISG_DESCRIPTIVE if g in found}

PAIRS = [("typeI", "Mono_Mac", "CD8T", True), ("typeI", "Mono_Mac", "EC", False),
         ("typeI", "Mono_Mac", "Fib", False), ("typeII", "Mono_Mac", "EC", True),
         ("typeII", "Mono_Mac", "Fib", True), ("typeII", "Mono_Mac", "CD8T", False),
         ("prolif", "CD4T", "CD8T", False)]
PAIRS = [p for p in PAIRS if f"{p[0]}_k2" in PROG
         and L.usable_broad(p[1], usable) and L.usable_broad(p[2], usable)]

broad = m.broad.to_numpy()
xy = m[["x", "y"]].to_numpy()
sec_of = m.block.to_numpy()          # (section x patient) block, see load_cells
unit_of = m[unit_col].to_numpy()

# ---------------------------------------------------------------- 3.1 grid decomposition
grid_rows, grid_nulls = [], {}
for prog, la, lb, _ in PAIRS:
    f = PROG[f"{prog}_k2"][0]
    for size in (L.GRID_MAIN,) + L.GRID_SENS:
        per_unit = {}
        for sec in pd.unique(sec_of):
            i = np.flatnonzero(sec_of == sec)
            r = L.grid_decompose(xy[i, 0], xy[i, 1], broad[i], f[i], f[i], la, lb, size,
                                 L.NPERM, rng)
            if r is None:
                continue
            grid_rows.append(dict(programme=prog, lineage_a=la, lineage_b=lb, grid_um=size,
                                  block=str(sec), unit=str(unit_of[i][0]), grids=r["grids"],
                                  rho=r["rho"], p_block=r["p"], nperm=r["nperm"]))
            per_unit.setdefault(str(unit_of[i][0]), []).append((r["rho"], r["null"]))
        if size == L.GRID_MAIN and len(per_unit) >= 2:
            o = np.median([np.median([x for x, _ in v]) for v in per_unit.values()])
            nl = np.median(np.vstack([np.median(np.vstack([n for _, n in v]), 0)
                                      for v in per_unit.values()]), 0)
            grid_nulls[(prog, la, lb)] = (float(o), nl)

# ---------------------------------------------------------------- 3.2/3.3 multi-radius proximity
sec_rows, ctrl_rows, lin_rows, prox_nulls = [], [], [], {}
for prog, la, lb, _ in PAIRS:
    f = PROG[f"{prog}_k2"][0]
    per_unit = {r: {} for r in L.RADII}
    for sec in pd.unique(sec_of):
        i = np.flatnonzero(sec_of == sec)
        d_xy, d_broad, d_f = xy[i], broad[i], f[i]
        a = (d_broad == la) & d_f
        pool = d_broad == lb
        b = pool & d_f
        for r in L.RADII:
            res = L.prox_test(d_xy, a, b, pool, r, L.NPERM, rng)
            if res is None:
                continue
            o, nm, null = res
            e = L.log2e(o, nm)
            sec_rows.append(dict(programme=prog, lineage_a=la, lineage_b=lb, kind="candidate",
                                 radius=float(r), block=str(sec), unit=str(unit_of[i][0]),
                                 a_cells=int(a.sum()), b_cells=int(b.sum()),
                                 b_lineage=int(pool.sum()), obs=o, null_mean=nm, log2_enrich=e,
                                 p_block=L.perm_p(o, null), nperm=L.NPERM))
            if np.isfinite(e) and nm > 0:
                with np.errstate(divide="ignore", invalid="ignore"):
                    per_unit[r].setdefault(str(unit_of[i][0]), []).append(
                        (e, np.log2(np.maximum(null, 1e-9) / nm)))
        # lineage negative controls, main radius only
        for cl in L.LINEAGE_CONTROLS:
            if cl not in usable:
                continue
            pm = (m.pred.to_numpy()[i] == cl)
            res = L.prox_test(d_xy, a, pm, pm | pool, L.R_MAIN, L.NPERM_CTRL, rng)
            if res is None:
                continue
            o, nm, _ = res
            lin_rows.append(dict(programme=prog, lineage_a=la, lineage_b=lb, control=cl,
                                 radius=L.R_MAIN, block=str(sec), unit=str(unit_of[i][0]),
                                 obs=o, null_mean=nm, log2_enrich=L.log2e(o, nm)))
    for r in L.RADII:
        if len(per_unit[r]) >= 2:
            o = np.median([np.median([x for x, _ in v]) for v in per_unit[r].values()])
            nl = np.median(np.vstack([np.median(np.vstack([n for _, n in v]), 0)
                                      for v in per_unit[r].values()]), 0)
            prox_nulls[(prog, la, lb, r)] = (float(o), nl)

    # G-43 matched random markers at EVERY radius
    poolm = broad == lb
    target = float(f[poolm].mean()) if poolm.sum() else np.nan
    sel, frac = L.control_genes(cpos, cgenes, poolm, target, n=L.N_CTRL)
    print(f"{prog} {la}x{lb} control target {target:.4f} matched {len(sel)}", flush=True)
    for sec in pd.unique(sec_of):
        i = np.flatnonzero(sec_of == sec)
        a = (broad[i] == la) & f[i]
        rows = L.radius_controls(xy[i], a, broad[i] == lb, cpos[i], cgenes, sel, L.RADII,
                                 L.NPERM_CTRL, rng, str(unit_of[i][0]), str(sec))
        for d in rows:
            d.update(programme=prog, lineage_a=la, lineage_b=lb)
        ctrl_rows += rows

# ---------------------------------------------------------------- 3.4 ligand sourcing
lig_rows = []
for prog in [p for p in ("typeI", "typeII") if f"{p}_k2" in PROG]:
    f = PROG[f"{prog}_k2"][0]
    for gene, lf in LIG.items():
        for sec in pd.unique(sec_of):
            i = np.flatnonzero(sec_of == sec)
            if lf[i].sum() < L.MIN_CELLS_SECTION:
                lig_rows.append(dict(programme=prog, ligand=gene, block=str(sec),
                                     unit=str(unit_of[i][0]), ligand_pos=int(lf[i].sum()),
                                     status="below_detection_minimum"))
                continue
            g = L.grid_id(xy[i, 0], xy[i, 1], L.GRID_MAIN)
            gids, inv = np.unique(g, return_inverse=True)
            n_g = np.bincount(inv, minlength=len(gids))
            rate = np.bincount(inv, weights=f[i].astype(float), minlength=len(gids)) / np.maximum(n_g, 1)
            ok = n_g >= L.MIN_CELLS_GRID
            if ok.sum() < 4:
                continue
            thr = np.quantile(rate[ok], .75)
            hi = np.isin(inv, np.flatnonzero(ok & (rate >= thr)))
            lo = np.isin(inv, np.flatnonzero(ok & (rate < thr)))
            if hi.sum() < L.MIN_CELLS_GRID or lo.sum() < L.MIN_CELLS_GRID:
                continue
            obs = float(lf[i][hi].mean() - lf[i][lo].mean())
            keep = ok[inv]
            null = L.label_shuffle_null(lf[i][keep], inv[keep], L.NPERM, rng)
            lig_rows.append(dict(programme=prog, ligand=gene, block=str(sec),
                                 unit=str(unit_of[i][0]), ligand_pos=int(lf[i].sum()),
                                 ligand_frac=float(lf[i].mean()), grids=int(ok.sum()),
                                 diff_hi_minus_lo=obs, p_block=L.perm_p(obs, null),
                                 nperm=L.NPERM, status="tested"))

# ---------------------------------------------------------------- write
S = pd.DataFrame(sec_rows); C = pd.DataFrame(ctrl_rows)
for name, df in (("grid_sections", pd.DataFrame(grid_rows)), ("prox_sections", S),
                 ("marker_controls", C), ("lineage_controls", pd.DataFrame(lin_rows)),
                 ("ligand_sections", pd.DataFrame(lig_rows))):
    df.round(5).to_csv(OUT / f"{name}.tsv", sep="\t", index=False)

summ = []
for prog, la, lb, _ in PAIRS:
    sel = S[(S.programme == prog) & (S.lineage_a == la) & (S.lineage_b == lb)
            & (S.kind == "candidate")]
    csel = C[(C.programme == prog) & (C.lineage_a == la) & (C.lineage_b == lb)] if len(C) else C
    t = L.summarise(sel, csel)
    t.insert(0, "lineage_b", lb); t.insert(0, "lineage_a", la); t.insert(0, "programme", prog)
    summ.append(t)
pd.concat(summ, ignore_index=True).round(4).to_csv(OUT / "summary.tsv", sep="\t", index=False)

keys = sorted(prox_nulls)
np.savez_compressed(OUT / "pooled_null.npz",
                    keys=np.array([f"2A|{a}|{b}|{c}|{d}" for a, b, c, d in keys]),
                    obs=np.array([prox_nulls[k][0] for k in keys]),
                    null=np.vstack([prox_nulls[k][1] for k in keys]) if keys else np.zeros((0, L.NPERM)))
gk = sorted(grid_nulls)
if gk:
    np.savez_compressed(OUT / "grid_pooled_null.npz",
                        keys=np.array([f"2Agrid|{a}|{b}|{c}" for a, b, c in gk]),
                        obs=np.array([grid_nulls[k][0] for k in gk]),
                        null=np.vstack([grid_nulls[k][1] for k in gk]))
(OUT / "complete.json").write_text(json.dumps(dict(
    panel=PANEL, platform=L.panel_platform(PANEL), cells=int(len(m)),
    units=int(m[unit_col].nunique()), sections=int(m.section.nunique()),
    blocks=int(m.block.nunique()),
    pairs=[list(p[:3]) for p in PAIRS],
    programme_genes={k: v[1] for k, v in PROG.items()},
    descriptive_only=sorted(DESCRIPTIVE), ligands_on_panel=sorted(LIG),
    usable_classes=sorted(usable),
    not_measurable=sorted(set(gate.label) - usable),
    nperm=dict(candidate=L.NPERM, control=L.NPERM_CTRL)), indent=1, ensure_ascii=False))
print("PASS ws2_spatial_isg", PANEL, flush=True)
