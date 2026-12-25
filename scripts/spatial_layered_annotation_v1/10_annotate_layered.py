"""Generalized three-layer spatial cell annotator (S0 gate -> Layer 1 broad / Layer 2 gated fine / Layer 3 marker & program)
(plan: docs/SPATIAL_LAYERED_ANNOTATION_PLAN_20261216.md).

Upgrades spatial_tierB_TNBC_pilot_20261209/10_annotate.py with:
1. Cancer-matched reference pruning (--drop-ref-labels eliminates cross-organ false positives such as Melanocytic_nonmalignant).
2. Explicit three-layer output in a single chunked HDF5 pass:
   - Layer 1: broad_label + broad_prob (posterior sum over fine members of each broad class; Parenchyma merges parenchymal classes).
   - Layer 2: fine_label_gated (S0 status == usable only; non-usable rolled back to <broad>_not_measurable), fine_prob,
              fine_margin (p1 - p2), fine_highconf (fine_usable & fine_prob >= 0.50 & fine_margin >= 0.15).
   - Layer 3: compartment-gated imaging marker-positive flags (mk_*_pos) and per-cell log1p(CP1K) continuous program scores (prog_*).

usage: 10_annotate_layered.py --panel NAME S0_RUN_DIR H5AD OUT_DIR
       [--spec spatial_annotation_specs.json] [--cancer STR] [--min-tx 0] [--threads 8] [--max-cells 0]"""
import argparse, json, sys, time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.linear_model import SGDClassifier
from sklearn.preprocessing import MaxAbsScaler

SEED_THIN, SEED_FIT = 20261216, 20261208


def strs(ds):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in ds[:]], dtype=object)


def read_obs_col(obs_grp, col):
    if col not in obs_grp:
        return None
    g = obs_grp[col]
    if isinstance(g, h5py.Group) and 'categories' in g and 'codes' in g:
        c = strs(g['categories'])
        k = g['codes'][:]
        return np.where(k >= 0, c[np.maximum(k, 0)], 'NA').astype(object)
    v = g[:]
    if v.dtype.kind in ('S', 'O', 'U'):
        return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in v], dtype=object)
    return v


def normalise_cp1k(X):
    tot = np.asarray(X.sum(1)).ravel()
    Y = (sp.diags(1000.0 / np.maximum(tot, 1.0)) @ X.astype(np.float64)).tocsr()
    Y.data = np.log1p(Y.data)
    return Y


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--panel', required=True)
    ap.add_argument('s0')
    ap.add_argument('h5ad')
    ap.add_argument('out')
    ap.add_argument('--spec', default=str(Path(__file__).with_name('spatial_annotation_specs.json')))
    ap.add_argument('--cancer', default='', help='Override atlas_cancer for Malignant reference matching (use PAN for pan-cancer pool)')
    ap.add_argument('--drop-ref-labels', default='', help='Comma-separated reference labels to exclude (overrides spec)')
    ap.add_argument('--min-tx', type=int, default=0, help='Override min_tx from spec when > 0')
    ap.add_argument('--highconf-prob', type=float, default=0.50)
    ap.add_argument('--highconf-margin', type=float, default=0.15)
    ap.add_argument('--chunk', type=int, default=100000)
    ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--max-cells', type=int, default=0, help='Smoke test cap on spatial cells (0 = all)')
    a = ap.parse_args()

    t0 = time.time()
    say = lambda *m: print(f'[{a.panel}]', *m, round(time.time() - t0), 's', flush=True)

    spec_all = json.loads(Path(a.spec).read_text())
    broad_map = spec_all['broad_map']
    pcfg = spec_all['panels'].get(a.panel, {})
    cancer_target = a.cancer if a.cancer else pcfg.get('atlas_cancer', 'PAN')
    drop_labels = set(x.strip() for x in a.drop_ref_labels.split(',') if x.strip()) if a.drop_ref_labels else set(pcfg.get('drop_ref_labels', []))
    min_tx = a.min_tx if a.min_tx > 0 else int(pcfg.get('min_tx', 40))
    var_flag = pcfg.get('var_flag', None)

    S0, out = Path(a.s0), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    gate_dir = S0 / 'gate' / a.panel
    final = pd.read_csv(gate_dir / 'final_labels.tsv', sep='\t')
    members = pd.read_csv(gate_dir / 'final_label_members.tsv', sep='\t')
    assert members.r4_label.is_unique, 'Duplicate r4_label in final_label_members.tsv'
    lab_map = dict(zip(members.r4_label, members.final_label))
    usable_set = set(final.label[final.status == 'usable'])
    not_meas_set = set(final.label[final.status != 'usable'])
    say('S0 gate loaded: usable', len(usable_set), 'not_measurable', len(not_meas_set), 'drop_ref', sorted(drop_labels))

    # ---- 1. Load & prune S0 reference
    X = sp.load_npz(S0 / 'reference/ref_counts.npz').tocsr()
    rgenes = pd.Index([g.strip() for g in open(S0 / 'reference/ref_genes.txt')])
    obs = pd.read_csv(S0 / 'reference/ref_obs.tsv.gz', sep='\t', keep_default_na=False)
    pg = [g.strip() for g in open(S0 / f'panels/{a.panel}.genes.txt')]
    used = [g for g in pg if g in rgenes]
    assert len(used) >= 100, f'Too few shared genes ({len(used)}) for {a.panel}'

    cancer_norm = obs.cancer.astype(str).str.replace('_', ' ').str.strip()
    target_norm = cancer_target.replace('_', ' ').strip()
    if target_norm.upper() == 'PAN':
        mal_ok = np.ones(len(obs), dtype=bool)
    else:
        mal_ok = (obs.label != 'Malignant') | (cancer_norm == target_norm)
    drop_ok = ~obs.label.isin(drop_labels)
    keep = (mal_ok & drop_ok).to_numpy()
    n_mal = int(((obs.label == 'Malignant') & keep).sum())
    assert n_mal > 0, f'Zero Malignant reference cells matched cancer="{cancer_target}"'
    X = X[keep][:, rgenes.get_indexer(used)]
    obs = obs[keep].reset_index(drop=True)
    say('reference kept', X.shape, 'malignant', n_mal)

    # Depth thinning matched to panel depth distribution
    depth = np.load(S0 / f'panels/{a.panel}.depth.npy')
    rng = np.random.default_rng(SEED_THIN)
    X = X.astype(np.int64)
    tot_r = np.asarray(X.sum(1)).ravel()
    pool = depth[depth >= min_tx]
    target = rng.choice(pool, size=X.shape[0], replace=True)
    prob_thin = np.minimum(1.0, target / np.maximum(tot_r, 1))
    Y = X.copy()
    Y.data = rng.binomial(X.data, np.repeat(prob_thin, np.diff(X.indptr)))
    Y.eliminate_zeros()
    ok = np.asarray(Y.sum(1)).ravel() >= min_tx
    y = obs.label.map(lab_map).to_numpy().astype(object)[ok]
    assert not pd.isna(y).any(), 'Unmapped reference labels found'
    # Guard against any mapped label still in drop_labels
    keep_y = np.array([lbl not in drop_labels for lbl in y], dtype=bool)
    Y_fit = Y[ok][keep_y]
    y_fit = y[keep_y]

    Z = normalise_cp1k(Y_fit)
    scaler = MaxAbsScaler().fit(Z)
    clf = SGDClassifier(loss='log_loss', alpha=1e-4, class_weight='balanced', max_iter=30, tol=None,
                        random_state=SEED_FIT, n_jobs=a.threads)
    clf.fit(scaler.transform(Z), y_fit)
    classes = np.array(clf.classes_, dtype=object)
    train_acc = float((clf.predict(scaler.transform(Z)) == y_fit).mean())
    say('classifier fitted: classes', len(classes), 'train_acc', round(train_acc, 4))

    # Map classifier classes -> Layer 1 broad classes and S0 usability
    cls_broad = np.array([broad_map.get(c, 'Other') for c in classes], dtype=object)
    broad_names = np.array(sorted(set(cls_broad)), dtype=object)
    # Matrix (n_classes x n_broad) to sum fine probabilities into broad probabilities
    B_mat = np.zeros((len(classes), len(broad_names)), dtype=np.float64)
    for ci, cb in enumerate(cls_broad):
        B_mat[ci, np.where(broad_names == cb)[0][0]] = 1.0
    cls_usable = np.array([c in usable_set for c in classes], dtype=bool)
    cls_gated = np.array([c if c in usable_set else f'{broad_map.get(c, "Other")}_not_measurable' for c in classes], dtype=object)

    # ---- 2. Single-pass chunked spatial prediction + Layer 3 markers & continuous programs
    progs_spec = spec_all['layer3_programs']
    flags_spec = spec_all['layer3_binary_flags']

    with h5py.File(a.h5ad, 'r') as f:
        var = f['var']
        sgenes = strs(var[var.attrs['_index']])
        sgene_idx = pd.Index(sgenes)
        shared = var[var_flag][:].astype(bool) if (var_flag and var_flag in var) else np.ones(len(sgenes), dtype=bool)
        gpos = sgene_idx.get_indexer(used)
        assert (gpos >= 0).all(), 'Panel genes missing from spatial h5ad'
        col_to_feat = np.full(len(sgenes), -1, dtype=np.int32)
        col_to_feat[gpos] = np.arange(len(used), dtype=np.int32)

        # Resolve Layer-3 program & binary flag gene columns directly against full spatial var
        prog_cols = {}
        prog_audit = {}
        for pname, gs in progs_spec.items():
            present = [g for g in gs if g in sgene_idx and shared[sgene_idx.get_loc(g)]]
            missing = [g for g in gs if g not in present]
            prog_cols[pname] = np.array([sgene_idx.get_loc(g) for g in present], dtype=np.int32)
            prog_audit[pname] = dict(defined=len(gs), present=len(present), genes_present=present, genes_missing=missing)

        flag_cols = {}
        flag_audit = {}
        for fname, fcfg in flags_spec.items():
            present = [g for g in fcfg['genes'] if g in sgene_idx and shared[sgene_idx.get_loc(g)]]
            flag_cols[fname] = (set(fcfg['broad_in']), np.array([sgene_idx.get_loc(g) for g in present], dtype=np.int32), int(fcfg['min_genes_pos']))
            flag_audit[fname] = dict(broad_in=fcfg['broad_in'], genes_present=present, min_genes_pos=int(fcfg['min_genes_pos']))

        Xs = f['layers/counts'] if 'layers' in f and 'counts' in f['layers'] else f['X']
        indptr = Xs['indptr'][:]
        n_total = len(indptr) - 1
        n = min(n_total, a.max_cells) if a.max_cells > 0 else n_total

        obs_g = f['obs']
        cell_ids = strs(obs_g[obs_g.attrs['_index']])[:n]
        meta_dict = {'cell': cell_ids}
        for col in ('patient_key', 'sample_key', 'section_key', 'fov_key', 'treatment', 'response', 'author_celltype', 'tissue', 'region'):
            v = read_obs_col(obs_g, col)
            if v is not None:
                meta_dict[col] = v[:n]
        if 'obsm' in f and 'spatial' in f['obsm']:
            xy = f['obsm/spatial'][:n]
            meta_dict['x'], meta_dict['y'] = xy[:, 0].astype(np.float32), xy[:, 1].astype(np.float32)
        else:
            xc, yc = read_obs_col(obs_g, 'x_centroid'), read_obs_col(obs_g, 'y_centroid')
            if xc is not None and yc is not None:
                meta_dict['x'], meta_dict['y'] = xc[:n].astype(np.float32), yc[:n].astype(np.float32)
        meta = pd.DataFrame(meta_dict)

        dep = np.zeros(n, dtype=np.float32)
        broad_label = np.full(n, 'low_depth', dtype=object)
        broad_prob = np.full(n, np.nan, dtype=np.float32)
        paren_prob = np.full(n, np.nan, dtype=np.float32)
        fine_raw = np.full(n, 'low_depth', dtype=object)
        fine_gated = np.full(n, 'low_depth', dtype=object)
        fine_prob = np.full(n, np.nan, dtype=np.float32)
        fine_margin = np.full(n, np.nan, dtype=np.float32)
        fine_usable = np.zeros(n, dtype=bool)
        fine_highconf = np.zeros(n, dtype=bool)

        prog_arrays = {pn: np.full(n, np.nan, dtype=np.float32) for pn in prog_cols}
        flag_arrays = {fn: np.zeros(n, dtype=np.uint8) for fn in flag_cols}
        paren_idx = int(np.where(broad_names == 'Parenchyma')[0][0]) if 'Parenchyma' in broad_names else -1

        # Pre-gather union of Layer-3 columns for fast slicing per chunk
        l3_union = sorted({int(c) for arr in prog_cols.values() for c in arr} | {int(c) for _, arr, _ in flag_cols.values() for c in arr})
        l3_map = np.full(len(sgenes), -1, dtype=np.int32)
        for j, c in enumerate(l3_union):
            l3_map[c] = j
        prog_local = {pn: np.array([l3_map[c] for c in arr], dtype=np.int32) for pn, arr in prog_cols.items()}
        flag_local = {fn: (bs, np.array([l3_map[c] for c in arr], dtype=np.int32), mg) for fn, (bs, arr, mg) in flag_cols.items()}

        for s in range(0, n, a.chunk):
            e = min(s + a.chunk, n)
            a0, b0 = int(indptr[s]), int(indptr[e])
            data = Xs['data'][a0:b0].astype(np.float64)
            idx = Xs['indices'][a0:b0]
            ip = indptr[s:e + 1] - a0
            row = np.repeat(np.arange(e - s, dtype=np.int32), np.diff(ip))
            m_sh = shared[idx]
            d_chunk = np.bincount(row[m_sh], weights=data[m_sh], minlength=e - s)
            dep[s:e] = d_chunk.astype(np.float32)

            good = np.where(d_chunk >= min_tx)[0]
            if len(good):
                mu = col_to_feat[idx] >= 0
                C_clf = sp.csr_matrix((data[mu], (row[mu], col_to_feat[idx[mu]])), shape=(e - s, len(used)))
                P = clf.predict_proba(scaler.transform(normalise_cp1k(C_clf[good])))
                # Top-2 probabilities for margin
                top2 = np.argpartition(P, -2, axis=1)[:, -2:]
                p_a = P[np.arange(len(good)), top2[:, 0]]
                p_b = P[np.arange(len(good)), top2[:, 1]]
                swap = p_b >= p_a
                j1 = np.where(swap, top2[:, 1], top2[:, 0])
                p1 = np.where(swap, p_b, p_a)
                p2 = np.where(swap, p_a, p_b)
                mg = p1 - p2

                # Layer 1: broad posterior sums
                PB = P @ B_mat
                jb = PB.argmax(1)
                pb1 = PB[np.arange(len(good)), jb]
                bl_good = broad_names[jb]

                gs_idx = s + good
                broad_label[gs_idx] = bl_good
                broad_prob[gs_idx] = pb1.astype(np.float32)
                if paren_idx >= 0:
                    paren_prob[gs_idx] = PB[:, paren_idx].astype(np.float32)
                fine_raw[gs_idx] = classes[j1]
                fine_gated[gs_idx] = cls_gated[j1]
                fine_prob[gs_idx] = p1.astype(np.float32)
                fine_margin[gs_idx] = mg.astype(np.float32)
                fu = cls_usable[j1]
                fine_usable[gs_idx] = fu
                fine_highconf[gs_idx] = fu & (p1 >= a.highconf_prob) & (mg >= a.highconf_margin)

                # Layer 3: continuous log1p(CP1K) program scores + binary marker flags
                if len(l3_union):
                    ml3 = l3_map[idx] >= 0
                    C_l3 = sp.csr_matrix((data[ml3], (row[ml3], l3_map[idx[ml3]])), shape=(e - s, len(l3_union)))
                    C_l3_good = C_l3[good]
                    L_l3 = (sp.diags(1000.0 / np.maximum(d_chunk[good], 1.0)) @ C_l3_good).tocsr()
                    L_l3.data = np.log1p(L_l3.data)
                    L_dense = L_l3.toarray().astype(np.float32)
                    C_pos = (C_l3_good > 0).toarray()
                    for pn, cols in prog_local.items():
                        if len(cols):
                            prog_arrays[pn][gs_idx] = L_dense[:, cols].mean(1)
                    for fn, (bset, cols, min_g) in flag_local.items():
                        if len(cols):
                            in_b = np.isin(bl_good, list(bset))
                            pos_n = C_pos[:, cols].sum(1)
                            flag_arrays[fn][gs_idx] = (in_b & (pos_n >= min_g)).astype(np.uint8)
            say(f'annotated {e}/{n}')

    meta['depth'] = dep
    meta['broad_label'] = broad_label
    meta['broad_prob'] = broad_prob
    meta['parenchyma_prob'] = paren_prob
    meta['fine_label_raw'] = fine_raw
    meta['fine_label_gated'] = fine_gated
    meta['fine_prob'] = fine_prob
    meta['fine_margin'] = fine_margin
    meta['fine_usable'] = fine_usable
    meta['fine_highconf'] = fine_highconf
    for fn, arr in flag_arrays.items():
        meta[f'mk_{fn}'] = arr
    for pn, arr in prog_arrays.items():
        meta[f'prog_{pn}'] = arr

    meta.to_pickle(out / 'cells_layered_PRIVATE.pkl')

    # ---- 3. Public-safe aggregate summary tables (no per-cell / per-patient IDs)
    pred_mask = meta.broad_label.ne('low_depth')
    sub = meta[pred_mask]
    b_sum = sub.groupby('broad_label').agg(
        cells=('depth', 'size'),
        frac=('depth', lambda s: round(len(s) / max(1, len(sub)), 5)),
        median_depth=('depth', 'median'),
        median_broad_prob=('broad_prob', 'median'),
        frac_broad_prob_ge05=('broad_prob', lambda s: round(float((s >= 0.5).mean()), 4)),
    ).sort_values('cells', ascending=False)
    b_sum.to_csv(out / 'layer1_broad_summary.tsv', sep='\t')

    f_sum = sub.groupby('fine_label_gated').agg(
        cells=('depth', 'size'),
        frac=('depth', lambda s: round(len(s) / max(1, len(sub)), 5)),
        usable=('fine_usable', 'first'),
        median_prob=('fine_prob', 'median'),
        median_margin=('fine_margin', 'median'),
        frac_highconf=('fine_highconf', lambda s: round(float(s.mean()), 4)),
    ).sort_values('cells', ascending=False)
    f_sum.to_csv(out / 'layer2_fine_summary.tsv', sep='\t')

    mk_rows = []
    for fn, (bset, _, _) in flag_cols.items():
        in_b = sub.broad_label.isin(bset)
        n_b = int(in_b.sum())
        n_pos = int(sub.loc[in_b, f'mk_{fn}'].sum()) if n_b else 0
        mk_rows.append(dict(flag=fn, compartment='|'.join(sorted(bset)), compartment_cells=n_b,
                            pos_cells=n_pos, pos_frac=round(n_pos / max(1, n_b), 5)))
    pd.DataFrame(mk_rows).to_csv(out / 'layer3_marker_pos_summary.tsv', sep='\t', index=False)

    pr_rows = []
    for pn, au in prog_audit.items():
        vals = sub[f'prog_{pn}'].dropna()
        pr_rows.append(dict(program=pn, genes_defined=au['defined'], genes_present=au['present'],
                            genes_missing=','.join(au['genes_missing']),
                            mean=round(float(vals.mean()), 4) if len(vals) else np.nan,
                            p50=round(float(vals.median()), 4) if len(vals) else np.nan,
                            p90=round(float(vals.quantile(0.9)), 4) if len(vals) else np.nan,
                            frac_gt0=round(float((vals > 0).mean()), 4) if len(vals) else np.nan))
    pd.DataFrame(pr_rows).to_csv(out / 'layer3_program_summary.tsv', sep='\t', index=False)

    receipt = dict(
        panel=a.panel, h5ad=str(a.h5ad), atlas_cancer=cancer_target, drop_ref_labels=sorted(drop_labels),
        min_tx=min_tx, highconf_prob=a.highconf_prob, highconf_margin=a.highconf_margin,
        genes_used_clf=len(used), reference_cells_fit=int(len(y_fit)), malignant_ref_cells=n_mal,
        classes_fit=len(classes), train_accuracy=round(train_acc, 4),
        s0_usable=sorted(usable_set), s0_not_measurable=sorted(not_meas_set),
        cells_total=int(n), cells_predicted=int(pred_mask.sum()), cells_low_depth=int((~pred_mask).sum()),
        frac_predicted=round(float(pred_mask.mean()), 4),
        frac_broad_prob_ge05=round(float((sub.broad_prob >= 0.5).mean()), 4) if len(sub) else 0.0,
        frac_fine_highconf=round(float(sub.fine_highconf.mean()), 4) if len(sub) else 0.0,
        layer3_program_audit=prog_audit, layer3_flag_audit=flag_audit,
        seconds=int(time.time() - t0)
    )
    (out / 'annotate_receipt.json').write_text(json.dumps(receipt, indent=1, ensure_ascii=False))
    print(json.dumps({k: v for k, v in receipt.items() if k not in ('s0_usable', 's0_not_measurable', 'layer3_program_audit', 'layer3_flag_audit')}, indent=1))
    say('ANNOTATE_LAYERED_DONE')


if __name__ == '__main__':
    sys.exit(main())
