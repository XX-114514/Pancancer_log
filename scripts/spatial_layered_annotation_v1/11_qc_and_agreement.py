"""Spatial annotation QC and optional Gate-A author-label agreement auditor
(plan: docs/SPATIAL_LAYERED_ANNOTATION_PLAN_20261216.md).

Runs three checks on cells_layered_PRIVATE.pkl:
1. Six-group lineage marker internal QC (checks on <=100k stratified subsample of H5AD that each of 6 major lineage
   marker sets attains its highest mean log1p(CP1K) expression in its matching Layer-1 broad group; >=5/6 passes).
2. Unit-level depth-bias audit (Spearman rho between unit median depth and each Layer-1 broad fraction / highconf rate;
   flags |rho| > 0.35).
3. Optional Gate-A author-label agreement (when author labels exist in obs or external --author-tsv).

usage: 11_qc_and_agreement.py --panel NAME H5AD ANNOT_DIR OUT_DIR
       [--spec spatial_annotation_specs.json] [--unit-col patient_key] [--author-tsv PATH] [--author-col author_celltype]"""
import argparse, json, sys, time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp


def strs(ds):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in ds[:]], dtype=object)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--panel', required=True)
    ap.add_argument('h5ad')
    ap.add_argument('annot_dir')
    ap.add_argument('out')
    ap.add_argument('--spec', default=str(Path(__file__).with_name('spatial_annotation_specs.json')))
    ap.add_argument('--unit-col', default='')
    ap.add_argument('--author-tsv', default='', help='Optional external TSV with columns cell,author_label (e.g., MEL author RDS export)')
    ap.add_argument('--author-col', default='author_celltype')
    ap.add_argument('--qc-sub', type=int, default=100000)
    ap.add_argument('--seed', type=int, default=20261216)
    a = ap.parse_args()

    t0 = time.time()
    spec_all = json.loads(Path(a.spec).read_text())
    pcfg = spec_all['panels'].get(a.panel, {})
    unit_col = a.unit_col if a.unit_col else pcfg.get('unit_col', 'patient_key')
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    d = pd.read_pickle(Path(a.annot_dir) / 'cells_layered_PRIVATE.pkl')
    if unit_col not in d.columns:
        for cand in ('patient_key', 'sample_key', 'section_key'):
            if cand in d.columns:
                unit_col = cand
                break
    pred = d[d.broad_label.ne('low_depth')].copy()

    # ---- 1. Six-group lineage marker internal QC
    qc_markers = dict(spec_all['lineage_qc_markers'])
    if pcfg.get('parenchyma_qc_genes'):
        qc_markers['Parenchyma'] = pcfg['parenchyma_qc_genes']
    qc_groups = spec_all['lineage_qc_broad_groups']
    b2q = {b: q for q, bs in qc_groups.items() for b in bs}
    pred['qc_group'] = pred.broad_label.map(b2q).fillna('Other')

    rng = np.random.default_rng(a.seed)
    idx_keep = []
    for qg, sub_df in pred.groupby('qc_group'):
        if qg == 'Other':
            continue
        cap = max(2000, a.qc_sub // max(1, len(qc_groups)))
        ix = sub_df.index.to_numpy()
        idx_keep.append(ix if len(ix) <= cap else rng.choice(ix, cap, replace=False))
    sub_rows = np.sort(np.concatenate(idx_keep))
    sub_qg = pred.loc[sub_rows, 'qc_group'].to_numpy()
    sub_dep = pred.loc[sub_rows, 'depth'].to_numpy().astype(np.float64)

    with h5py.File(a.h5ad, 'r') as f:
        var = f['var']
        sgenes = pd.Index(strs(var[var.attrs['_index']]))
        all_qgenes = sorted({g for gs in qc_markers.values() for g in gs if g in sgenes})
        gpos = np.array([sgenes.get_loc(g) for g in all_qgenes], dtype=np.int32)
        col_map = np.full(len(sgenes), -1, dtype=np.int32)
        col_map[gpos] = np.arange(len(all_qgenes), dtype=np.int32)
        Xs = f['layers/counts'] if 'layers' in f and 'counts' in f['layers'] else f['X']
        indptr = Xs['indptr'][:]
        # Read only rows needed by chunking contiguous ranges
        mat = np.zeros((len(sub_rows), len(all_qgenes)), dtype=np.float32)
        for chunk_start in range(0, len(sub_rows), 50000):
            r_chunk = sub_rows[chunk_start:chunk_start + 50000]
            lo, hi = int(r_chunk[0]), int(r_chunk[-1]) + 1
            a0, b0 = int(indptr[lo]), int(indptr[hi])
            data = Xs['data'][a0:b0]
            indices = Xs['indices'][a0:b0]
            ip = indptr[lo:hi + 1] - a0
            for local_i, r_abs in enumerate(r_chunk):
                rr = int(r_abs - lo)
                s0, s1 = int(ip[rr]), int(ip[rr + 1])
                if s1 > s0:
                    cols = col_map[indices[s0:s1]]
                    m = cols >= 0
                    if m.any():
                        mat[chunk_start + local_i, cols[m]] = data[s0:s1][m]

    mat = np.log1p(mat * (1000.0 / np.maximum(sub_dep[:, None], 1.0)))
    g_local = {g: i for i, g in enumerate(all_qgenes)}
    qnames = list(qc_markers.keys())
    qc_mat = pd.DataFrame(index=qnames, columns=qnames, dtype=float)
    for row_grp in qnames:
        m_cells = sub_qg == row_grp
        if not m_cells.any():
            continue
        for col_set, gs in qc_markers.items():
            ci = [g_local[g] for g in gs if g in g_local]
            qc_mat.loc[row_grp, col_set] = round(float(mat[m_cells][:, ci].mean()), 4) if ci else np.nan
    qc_mat.to_csv(out / 'lineage_marker_qc_matrix.tsv', sep='\t')
    diag_hits = {}
    for col_set in qnames:
        col_s = qc_mat[col_set].dropna()
        diag_hits[col_set] = bool(len(col_s) > 0 and col_s.idxmax() == col_set)
    n_diag_pass = int(sum(diag_hits.values()))

    # ---- 2. Unit-level depth-bias audit & label unit coverage
    unit_dep = d.groupby(unit_col).depth.median().rename('median_depth')
    unit_b = pd.crosstab(pred[unit_col], pred.broad_label, normalize='index')
    unit_hc = pred.groupby(unit_col).fine_highconf.mean().rename('frac_fine_highconf')
    audit_rows = []
    if len(unit_dep) >= 3:
        for col in list(unit_b.columns):
            j = pd.concat([unit_dep, unit_b[col].rename('val')], axis=1).dropna()
            rho = float(j.corr(method='spearman').iloc[0, 1]) if len(j) >= 3 else np.nan
            audit_rows.append(dict(feature=f'broad::{col}', n_units=len(j), median_frac=round(float(j.val.median()), 4),
                                   spearman_depth=round(rho, 4) if not np.isnan(rho) else np.nan,
                                   flag_depth_bias=bool(abs(rho) > 0.35) if not np.isnan(rho) else False))
        jh = pd.concat([unit_dep, unit_hc], axis=1).dropna()
        rho_h = float(jh.corr(method='spearman').iloc[0, 1]) if len(jh) >= 3 else np.nan
        audit_rows.append(dict(feature='metric::frac_fine_highconf', n_units=len(jh),
                               median_frac=round(float(jh.frac_fine_highconf.median()), 4),
                               spearman_depth=round(rho_h, 4) if not np.isnan(rho_h) else np.nan,
                               flag_depth_bias=bool(abs(rho_h) > 0.35) if not np.isnan(rho_h) else False))
    pd.DataFrame(audit_rows).to_csv(out / 'unit_depth_audit.tsv', sep='\t', index=False)

    ufine = pd.crosstab(pred.fine_label_gated, pred[unit_col])
    cov = pd.DataFrame({
        'cells': ufine.sum(1),
        'units_ge50': (ufine >= 50).sum(1),
        'units_ge200': (ufine >= 200).sum(1),
        'median_per_unit': ufine.median(1),
        'median_prob': pred.groupby('fine_label_gated').fine_prob.median().round(4),
        'frac_highconf': pred.groupby('fine_label_gated').fine_highconf.mean().round(4),
    }).sort_values('cells', ascending=False)
    cov.to_csv(out / 'label_unit_coverage.tsv', sep='\t')

    # ---- 3. Optional author-label agreement (when available)
    author_summary = None
    author_series = None
    if a.author_tsv:
        ext = pd.read_csv(a.author_tsv, sep='\t')
        author_series = d.cell.map(dict(zip(ext.iloc[:, 0].astype(str), ext.iloc[:, 1].astype(str))))
    elif a.author_col in d.columns:
        author_series = d[a.author_col].astype(str)
    if author_series is not None:
        ev = d.assign(author_eval=author_series)
        ev = ev[ev.broad_label.ne('low_depth') & ev.author_eval.notna() & ~ev.author_eval.isin(['NA', 'unannotated', ''])]
        if len(ev):
            pd.crosstab(ev.author_eval, ev.broad_label).to_csv(out / 'author_vs_broad_confusion.tsv', sep='\t')
            pd.crosstab(ev.author_eval, ev.fine_label_gated).to_csv(out / 'author_vs_fine_confusion.tsv', sep='\t')
            author_summary = dict(evaluated_cells=int(len(ev)), n_author_classes=int(ev.author_eval.nunique()))

    rc = dict(
        panel=a.panel, unit_col=unit_col,
        units_count=int(len(unit_dep)),
        lineage_qc_diag_hits=diag_hits, lineage_qc_passed=n_diag_pass,
        lineage_qc_gate_pass=bool(n_diag_pass >= 5),
        depth_bias_flags=[r['feature'] for r in audit_rows if r['flag_depth_bias']],
        author_agreement=author_summary,
        seconds=int(time.time() - t0)
    )
    (out / 'qc_receipt.json').write_text(json.dumps(rc, indent=1, ensure_ascii=False))
    print(json.dumps(rc, indent=1))
    print('QC_AND_AGREEMENT_DONE', flush=True)


if __name__ == '__main__':
    sys.exit(main())
