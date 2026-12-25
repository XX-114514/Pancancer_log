"""Multi-scale spatial validation on three-layer annotated Xenium cohorts
(plan: docs/SPATIAL_LAYERED_ANNOTATION_PLAN_20261216.md).

Tests two pre-specified spatial axes per unit (patient / region) without model SEs or Wald z:
1. Immune region three-scale localization (0-30 um, 15-50 um spillover-free ring, 200 um matched grid):
   excess fraction of CXCL9/10+ Myeloid (and LAMP3+ DC) neighbors around anchor T states (both Layer-2 reference
   identities and Layer-3 marker-defined cells) relative to same-compartment non-anchor T cells.
2. Vascular-hypoxia distance gradient + endothelial-mural positive control:
   per-unit Spearman rho between distance from Parenchyma cell to nearest Endothelial cell and prog_Mal_Hypoxia,
   plus binned distance profile (0-25, 25-50, 50-100, 100-150, 150-200, >200 um) and 15-50 um Endothelial-Mural
   proximity enrichment relative to 200 um tile-matched expectation.

Inference: unit-level sign-flip permutation p (10,000 draws) + fraction of units with positive effect.
usage: 12_spatial_axis_validation.py --panel NAME ANNOT_DIR OUT_DIR
       [--spec spatial_annotation_specs.json] [--unit-col patient_key] [--section-col section_key] [--nperm 10000]"""
import argparse, json, sys, time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr


def sign_flip_perm_p(vals, nperm=10000, seed=20261216):
    x = np.asarray(vals, dtype=np.float64)
    x = x[np.isfinite(x)]
    if len(x) < 2:
        return np.nan, np.nan
    obs = float(np.median(x))
    rng = np.random.default_rng(seed)
    signs = rng.choice([-1.0, 1.0], size=(nperm, len(x)))
    null_med = np.median(signs * x[None, :], axis=1)
    p_two = float((np.sum(np.abs(null_med) >= abs(obs)) + 1) / (nperm + 1))
    return obs, p_two


def neighbor_target_frac(xy, query_idx, target_mask, r_max, r_min=0.0):
    """For each cell in query_idx, fraction of neighbors in (r_min, r_max] belonging to target_mask."""
    if len(query_idx) == 0:
        return np.array([], dtype=np.float64), np.array([], dtype=bool)
    tree = cKDTree(xy)
    q_xy = xy[query_idx]
    nb_hi = tree.query_ball_point(q_xy, r=r_max)
    nb_lo = tree.query_ball_point(q_xy, r=r_min) if r_min > 0 else None
    fracs = np.full(len(query_idx), np.nan, dtype=np.float64)
    valid = np.zeros(len(query_idx), dtype=bool)
    for k, (q_i, hi) in enumerate(zip(query_idx, nb_hi)):
        if r_min > 0:
            lo_set = set(nb_lo[k])
            cand = [j for j in hi if j != q_i and j not in lo_set]
        else:
            cand = [j for j in hi if j != q_i]
        if len(cand) >= 3:
            fracs[k] = float(target_mask[cand].mean())
            valid[k] = True
    return fracs, valid


def matched_grid_excess(xy, idx_a, idx_b, frac_a, frac_b, grid=200.0):
    """Mean (frac_a - frac_b) within 200 um x 200 um grid tiles containing >=1 valid anchor and >=1 valid control."""
    if len(idx_a) == 0 or len(idx_b) == 0:
        return np.nan, 0
    ga = np.floor(xy[idx_a] / grid).astype(np.int64)
    gb = np.floor(xy[idx_b] / grid).astype(np.int64)
    ta = pd.DataFrame({'gx': ga[:, 0], 'gy': ga[:, 1], 'v': frac_a}).dropna().groupby(['gx', 'gy']).v.agg(['mean', 'size'])
    tb = pd.DataFrame({'gx': gb[:, 0], 'gy': gb[:, 1], 'v': frac_b}).dropna().groupby(['gx', 'gy']).v.agg(['mean', 'size'])
    j = ta.join(tb, lsuffix='_a', rsuffix='_b', how='inner')
    if len(j) == 0:
        return np.nan, 0
    diff = (j['mean_a'] - j['mean_b']).to_numpy()
    w = np.minimum(j['size_a'].to_numpy(), j['size_b'].to_numpy()).astype(np.float64)
    return float(np.sum(diff * w) / np.sum(w)), int(len(j))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--panel', required=True)
    ap.add_argument('annot_dir')
    ap.add_argument('out')
    ap.add_argument('--spec', default=str(Path(__file__).with_name('spatial_annotation_specs.json')))
    ap.add_argument('--unit-col', default='')
    ap.add_argument('--section-col', default='')
    ap.add_argument('--min-anchor', type=int, default=15)
    ap.add_argument('--min-paren', type=int, default=100)
    ap.add_argument('--max-ec-dist', type=float, default=250.0)
    ap.add_argument('--nperm', type=int, default=10000)
    ap.add_argument('--seed', type=int, default=20261216)
    a = ap.parse_args()

    t0 = time.time()
    spec_all = json.loads(Path(a.spec).read_text())
    pcfg = spec_all['panels'].get(a.panel, {})
    unit_col = a.unit_col if a.unit_col else pcfg.get('unit_col', 'patient_key')
    sec_col = a.section_col if a.section_col else pcfg.get('section_col', 'section_key')
    excl_units = set(pcfg.get('primary_exclude_units', []))

    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    d = pd.read_pickle(Path(a.annot_dir) / 'cells_layered_PRIVATE.pkl')
    if unit_col not in d.columns:
        for cand in ('patient_key', 'sample_key', 'section_key'):
            if cand in d.columns:
                unit_col = cand
                break
    if sec_col not in d.columns:
        sec_col = unit_col

    d = d[d.broad_label.ne('low_depth') & d.x.notna() & d.y.notna()].copy()
    d['unit_id'] = d[unit_col].astype(str)
    d['sec_id'] = d[sec_col].astype(str)
    d['primary_eligible'] = ~d.unit_id.isin(excl_units)

    # Immune pairs: (pair_name, anchor_mask_fn, control_mask_fn, target_mask_fn)
    IMMUNE_PAIRS = [
        ('L3_CD4_CXCL13pos__vs__Mye_CXCL9_10pos',
         lambda df: df.mk_CD4_CXCL13_pos.eq(1),
         lambda df: df.broad_label.isin(['CD4T', 'T_NK']) & df.mk_CD4_CXCL13_pos.eq(0),
         lambda df: df.mk_Mye_CXCL9_10_pos.eq(1)),
        ('L3_CD8_Tex_mkpos__vs__Mye_CXCL9_10pos',
         lambda df: df.mk_CD8_Tex_mk_pos.eq(1),
         lambda df: df.broad_label.isin(['CD8T', 'T_NK']) & df.mk_CD8_Tex_mk_pos.eq(0),
         lambda df: df.mk_Mye_CXCL9_10_pos.eq(1)),
        ('L3_CD4_FOXP3pos__vs__Mye_CXCL9_10pos',
         lambda df: df.mk_CD4_FOXP3_pos.eq(1),
         lambda df: df.broad_label.isin(['CD4T', 'T_NK']) & df.mk_CD4_FOXP3_pos.eq(0),
         lambda df: df.mk_Mye_CXCL9_10_pos.eq(1)),
        ('L2_CD4T_CXCL13__vs__Mye_CXCL9_10pos',
         lambda df: df.fine_label_gated.eq('CD4T_CXCL13'),
         lambda df: df.broad_label.eq('CD4T') & df.fine_label_gated.ne('CD4T_CXCL13'),
         lambda df: df.mk_Mye_CXCL9_10_pos.eq(1)),
        ('L2_CD8T_Tex__vs__Mye_CXCL9_10pos',
         lambda df: df.fine_label_gated.eq('CD8T_Tex'),
         lambda df: df.broad_label.eq('CD8T') & df.fine_label_gated.ne('CD8T_Tex'),
         lambda df: df.mk_Mye_CXCL9_10_pos.eq(1)),
        ('L2_CD4T_CXCL13__vs__L2_CD8T_Tex',
         lambda df: df.fine_label_gated.eq('CD4T_CXCL13'),
         lambda df: df.broad_label.eq('CD4T') & df.fine_label_gated.ne('CD4T_CXCL13'),
         lambda df: df.fine_label_gated.eq('CD8T_Tex')),
    ]

    imm_sec_rows = []
    vasc_sec_rows = []
    bin_edges = [0.0, 25.0, 50.0, 100.0, 150.0, 200.0, np.inf]
    bin_labels = ['0-25', '25-50', '50-100', '100-150', '150-200', '>200']
    bin_rows = []

    for (unit_id, sec_id), sdf in d.groupby(['unit_id', 'sec_id'], sort=False):
        sdf = sdf.reset_index(drop=True)
        xy = sdf[['x', 'y']].to_numpy(dtype=np.float64)
        elig = bool(sdf.primary_eligible.iloc[0])

        # 1. Immune 3-scale localization
        for pname, fa, fb, ft in IMMUNE_PAIRS:
            ma = fa(sdf).to_numpy()
            mb = fb(sdf).to_numpy()
            mt = ft(sdf).to_numpy()
            ia, ib = np.flatnonzero(ma), np.flatnonzero(mb)
            if len(ia) < a.min_anchor or len(ib) < a.min_anchor or mt.sum() < 10:
                continue
            f30_a, v30_a = neighbor_target_frac(xy, ia, mt, r_max=30.0, r_min=0.0)
            f30_b, v30_b = neighbor_target_frac(xy, ib, mt, r_max=30.0, r_min=0.0)
            ex30 = float(np.nanmean(f30_a) - np.nanmean(f30_b)) if (v30_a.any() and v30_b.any()) else np.nan

            fr_a, vr_a = neighbor_target_frac(xy, ia, mt, r_max=50.0, r_min=15.0)
            fr_b, vr_b = neighbor_target_frac(xy, ib, mt, r_max=50.0, r_min=15.0)
            ex_ring = float(np.nanmean(fr_a) - np.nanmean(fr_b)) if (vr_a.any() and vr_b.any()) else np.nan

            ex_grid, n_tiles = matched_grid_excess(xy, ia, ib, f30_a, f30_b, grid=200.0)
            imm_sec_rows.append(dict(
                unit_id=unit_id, sec_id=sec_id, primary_eligible=elig, pair=pname,
                n_anchor=len(ia), n_control=len(ib), n_target=int(mt.sum()),
                excess_30um=ex30, excess_15_50um=ex_ring, excess_200um_grid=ex_grid, matched_tiles=n_tiles
            ))

        # 2. Vascular-hypoxia distance gradient + Endothelial-Mural local positive control
        ec_idx = np.flatnonzero(sdf.broad_label.eq('Endothelial').to_numpy())
        par_idx = np.flatnonzero(sdf.broad_label.eq('Parenchyma').to_numpy())
        mur_mask = sdf.broad_label.eq('Mural').to_numpy()
        ec_mur_excess = np.nan
        if len(ec_idx) >= 20 and mur_mask.sum() >= 20:
            # 15-50 um Mural neighbor excess around EC vs non-EC/non-Mural cells
            other_idx = np.flatnonzero(~sdf.broad_label.isin(['Endothelial', 'Mural']).to_numpy())
            if len(other_idx) >= 50:
                rng_o = np.random.default_rng(a.seed)
                if len(other_idx) > 20000:
                    other_idx = rng_o.choice(other_idx, 20000, replace=False)
                fe, ve = neighbor_target_frac(xy, ec_idx, mur_mask, r_max=50.0, r_min=15.0)
                fo, vo = neighbor_target_frac(xy, other_idx, mur_mask, r_max=50.0, r_min=15.0)
                if ve.any() and vo.any():
                    ec_mur_excess = float(np.nanmean(fe) - np.nanmean(fo))

        if len(ec_idx) >= 20 and len(par_idx) >= a.min_paren and 'prog_Mal_Hypoxia' in sdf.columns:
            tree_ec = cKDTree(xy[ec_idx])
            dist_ec, _ = tree_ec.query(xy[par_idx], k=1)
            hyp = sdf.loc[par_idx, 'prog_Mal_Hypoxia'].to_numpy(dtype=np.float64)
            ok_d = np.isfinite(hyp) & (dist_ec <= a.max_ec_dist)
            if ok_d.sum() >= a.min_paren:
                rho_d, _ = spearmanr(dist_ec[ok_d], hyp[ok_d])
                vasc_sec_rows.append(dict(
                    unit_id=unit_id, sec_id=sec_id, primary_eligible=elig,
                    n_ec=len(ec_idx), n_paren_eval=int(ok_d.sum()),
                    spearman_dist_hypoxia=float(rho_d), ec_mural_15_50um_excess=ec_mur_excess
                ))
                cats = pd.cut(dist_ec[np.isfinite(hyp)], bins=bin_edges, labels=bin_labels, include_lowest=True)
                bdf = pd.DataFrame({'bin': cats, 'hyp': hyp[np.isfinite(hyp)]}).groupby('bin', observed=False).hyp.agg(['mean', 'size']).reset_index()
                bdf['unit_id'] = unit_id; bdf['sec_id'] = sec_id; bdf['primary_eligible'] = elig
                bin_rows.append(bdf)

    # Aggregate to unit level & compute permutation p-values (primary eligible units)
    imm_df = pd.DataFrame(imm_sec_rows)
    imm_sum_rows = []
    if len(imm_df):
        imm_df.to_csv(out / 'immune_multiscale_per_section_PRIVATE.tsv', sep='\t', index=False)
        imm_u = imm_df[imm_df.primary_eligible].groupby(['pair', 'unit_id'])[
            ['excess_30um', 'excess_15_50um', 'excess_200um_grid']
        ].median().reset_index()
        for pname, g in imm_u.groupby('pair'):
            row = dict(pair=pname, n_units=int(len(g)))
            for col in ('excess_30um', 'excess_15_50um', 'excess_200um_grid'):
                v = g[col].dropna().to_numpy()
                med, pv = sign_flip_perm_p(v, nperm=a.nperm, seed=a.seed)
                row[f'{col}_median'] = round(med, 5) if np.isfinite(med) else np.nan
                row[f'{col}_pos_units'] = f'{int((v > 0).sum())}/{len(v)}'
                row[f'{col}_p_perm'] = round(pv, 5) if np.isfinite(pv) else np.nan
            imm_sum_rows.append(row)
    pd.DataFrame(imm_sum_rows).to_csv(out / 'immune_multiscale_summary.tsv', sep='\t', index=False)

    vasc_df = pd.DataFrame(vasc_sec_rows)
    vasc_sum = {}
    if len(vasc_df):
        vasc_df.to_csv(out / 'vascular_gradient_per_section_PRIVATE.tsv', sep='\t', index=False)
        vu = vasc_df[vasc_df.primary_eligible].groupby('unit_id')[['spearman_dist_hypoxia', 'ec_mural_15_50um_excess']].median()
        vh = vu.spearman_dist_hypoxia.dropna().to_numpy()
        vm = vu.ec_mural_15_50um_excess.dropna().to_numpy()
        med_h, p_h = sign_flip_perm_p(vh, nperm=a.nperm, seed=a.seed)
        med_m, p_m = sign_flip_perm_p(vm, nperm=a.nperm, seed=a.seed)
        vasc_sum = dict(
            n_units_hypoxia=int(len(vh)),
            hypoxia_rho_median=round(med_h, 5) if np.isfinite(med_h) else np.nan,
            hypoxia_pos_units=f'{int((vh > 0).sum())}/{len(vh)}',
            hypoxia_p_perm=round(p_h, 5) if np.isfinite(p_h) else np.nan,
            n_units_ec_mural=int(len(vm)),
            ec_mural_excess_median=round(med_m, 5) if np.isfinite(med_m) else np.nan,
            ec_mural_pos_units=f'{int((vm > 0).sum())}/{len(vm)}',
            ec_mural_p_perm=round(p_m, 5) if np.isfinite(p_m) else np.nan,
        )
    if bin_rows:
        bd = pd.concat(bin_rows, ignore_index=True)
        bd[bd.primary_eligible].groupby('bin', observed=False)['mean'].agg(['median', 'count']).to_csv(
            out / 'vascular_hypoxia_distance_bins.tsv', sep='\t'
        )

    rc = dict(panel=a.panel, unit_col=unit_col, section_col=sec_col, excluded_units=sorted(excl_units),
              nperm=a.nperm, immune_summary=imm_sum_rows, vascular_summary=vasc_sum, seconds=int(time.time() - t0))
    (out / 'axis_validation_receipt.json').write_text(json.dumps(rc, indent=1, ensure_ascii=False))
    print(json.dumps(rc, indent=1, ensure_ascii=False))
    print('SPATIAL_AXIS_VALIDATION_DONE', flush=True)


if __name__ == '__main__':
    sys.exit(main())
