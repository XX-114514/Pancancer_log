"""Synthetic end-to-end verification for the three-layer spatial annotation pipeline (10 -> 11 -> 12).

Builds a synthetic S0 reference (including Melanocytic_nonmalignant to verify drop_ref_labels pruning, and a failing S0
gate label T_NK_other to verify Layer-2 rollback) plus a synthetic spatial HDF5 with 4 patients, a planted chemokine-rich
immune region (CD4_CXCL13 + Mye_CXCL9/10 co-localized within 200 um tiles), and a planted endothelial-hypoxia distance
gradient (Parenchyma hypoxia rises with distance from Endothelial cells).

No real data is touched.
usage: test_spatial_layered_synthetic.py [--tmp-dir PATH]"""
import sys, json, argparse, subprocess, tempfile, shutil
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

ap = argparse.ArgumentParser()
ap.add_argument('--tmp-dir', default='')
a = ap.parse_args()

HERE = Path(__file__).resolve().parent
SPEC = json.loads((HERE / 'spatial_annotation_specs.json').read_text())
PY = sys.executable

tmp = Path(a.tmp_dir) if a.tmp_dir else Path(tempfile.mkdtemp(prefix='spatial_layered_synth_'))
tmp.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261216)

def run(cmd):
    print('RUN:', ' '.join(str(x) for x in cmd), flush=True)
    subprocess.run([str(x) for x in cmd], check=True)

try:
    # 1. Synthetic gene list covering all QC markers + Layer-3 programs + filler genes
    genes_set = []
    for gs in SPEC['lineage_qc_markers'].values():
        genes_set.extend(gs)
    for gs in SPEC['layer3_programs'].values():
        genes_set.extend(gs)
    for g in ['CA9', 'MITF', 'SOX10', 'CD27']:
        genes_set.append(g)
    genes = list(dict.fromkeys(genes_set)) + [f'SG_{i}' for i in range(120)]
    nG = len(genes)
    g2i = {g: i for i, g in enumerate(genes)}

    # 2. Synthetic S0 reference & gate for RCC_Xenium5K
    s0 = tmp / 's0'
    (s0 / 'reference').mkdir(parents=True)
    (s0 / 'panels').mkdir(parents=True)
    (s0 / 'gate' / 'RCC_Xenium5K').mkdir(parents=True)
    (s0 / 'reference' / 'ref_genes.txt').write_text('\n'.join(genes) + '\n')
    (s0 / 'panels' / 'RCC_Xenium5K.genes.txt').write_text('\n'.join(genes) + '\n')
    np.save(s0 / 'panels' / 'RCC_Xenium5K.depth.npy', rng.integers(150, 500, size=2000).astype(np.float32))

    ref_types = [
        ('Malignant', 'Renal cell carcinoma', ['EPCAM', 'CDH1', 'CA9', 'VEGFA', 'LDHA']),
        ('Malignant', 'Breast cancer', ['EPCAM', 'CDH1', 'MKI67']),
        ('Melanocytic_nonmalignant', 'Cutaneous melanoma', ['MLANA', 'MITF', 'SOX10']),
        ('CD4T_CXCL13', 'Renal cell carcinoma', ['CD3E', 'CD4', 'CXCL13', 'PDCD1', 'ICOS']),
        ('CD4T_Tm', 'Renal cell carcinoma', ['CD3E', 'CD4']),
        ('CD8T_Tex', 'Renal cell carcinoma', ['CD3E', 'CD8A', 'CD8B', 'LAG3', 'PDCD1', 'HAVCR2', 'TIGIT', 'TOX']),
        ('T_NK_other', 'Renal cell carcinoma', ['CD3E', 'CD8A']),
        ('Mye_Mono', 'Renal cell carcinoma', ['CD68', 'CSF1R', 'CD14', 'CXCL9', 'CXCL10']),
        ('Mye_mregDC', 'Renal cell carcinoma', ['CD68', 'LAMP3', 'CCR7', 'FSCN1', 'CD274']),
        ('B_mem', 'Renal cell carcinoma', ['MS4A1', 'CD79A', 'CD19', 'CD27']),
        ('EC_tip', 'Renal cell carcinoma', ['PECAM1', 'CDH5', 'CLDN5', 'ESM1', 'ANGPT2', 'PGF', 'KDR']),
        ('Str_CAF_matrix', 'Renal cell carcinoma', ['PDGFRA', 'FAP', 'COL5A1', 'POSTN', 'LRRC15']),
        ('Str_Pericyte', 'Renal cell carcinoma', ['RGS5', 'PDGFRB', 'MCAM', 'NOTCH3']),
    ]
    ref_mats, ref_obs = [], []
    for idx_t, (lab, canc, mgs) in enumerate(ref_types):
        nc = 80
        m = rng.poisson(0.6, size=(nc, nG)).astype(np.int32)
        for g in mgs:
            m[:, g2i[g]] += rng.poisson(18, size=nc)
        ref_mats.append(sp.csr_matrix(m))
        for j in range(nc):
            ref_obs.append(dict(row=len(ref_obs) + 1, cell_id=f'ref_{idx_t}_{j}', cancer=canc,
                                source=f'SRC_{j % 5}', class8='X', label=lab))
    sp.save_npz(s0 / 'reference' / 'ref_counts.npz', sp.vstack(ref_mats, format='csr'))
    pd.DataFrame(ref_obs).to_csv(s0 / 'reference' / 'ref_obs.tsv.gz', sep='\t', index=False)

    # S0 gate tables: T_NK_other marked not_measurable to verify Layer-2 rollback
    uniq_labs = sorted({x[0] for x in ref_types})
    pd.DataFrame({'final_label': uniq_labs, 'r4_label': uniq_labs}).to_csv(
        s0 / 'gate' / 'RCC_Xenium5K' / 'final_label_members.tsv', sep='\t', index=False
    )
    pd.DataFrame({
        'round': 3, 'label': uniq_labs, 'n_cells': 80, 'n_sources': 5, 'n_predicted': 80,
        'recall': [0.50 if l == 'T_NK_other' else 0.85 for l in uniq_labs],
        'precision': [0.50 if l == 'T_NK_other' else 0.85 for l in uniq_labs],
        'evaluable': True, 'passes': [l != 'T_NK_other' for l in uniq_labs],
        'status': ['not_measurable' if l == 'T_NK_other' else 'usable' for l in uniq_labs]
    }).to_csv(s0 / 'gate' / 'RCC_Xenium5K' / 'final_labels.tsv', sep='\t', index=False)

    # 3. Synthetic spatial HDF5: 4 patients, planted endothelial strip at x=50 and hypoxia rising with x,
    #    plus chemokine-rich immune region in x in [100, 180], y in [100, 180].
    sp_rows_mat, meta_rows = [], []
    for p_i in range(4):
        pat = f'P{p_i}'
        # Endothelial + Pericyte vessel wall at x ~ 40, y in [0, 400]
        for lab, mgs, n_c, xy_fn in [
            ('EC_tip', ['PECAM1', 'CDH5', 'CLDN5', 'ESM1', 'ANGPT2', 'PGF', 'KDR'], 40,
             lambda n: np.column_stack([rng.normal(40, 4, n), rng.uniform(0, 400, n)])),
            ('Str_Pericyte', ['RGS5', 'PDGFRB', 'MCAM', 'NOTCH3'], 40,
             lambda n: np.column_stack([rng.normal(62, 6, n), rng.uniform(0, 400, n)])),
            ('Str_CAF_matrix', ['PDGFRA', 'FAP', 'COL5A1', 'POSTN', 'LRRC15'], 40,
             lambda n: np.column_stack([rng.uniform(20, 380, n), rng.uniform(0, 400, n)])),
            ('B_mem', ['MS4A1', 'CD79A', 'CD19', 'CD27'], 30,
             lambda n: np.column_stack([rng.uniform(20, 380, n), rng.uniform(0, 400, n)])),
            # Immune chemokine-rich region centered at (150, 150)
            ('CD4T_CXCL13', ['CD3E', 'CD4', 'CXCL13', 'PDCD1', 'ICOS'], 35,
             lambda n: np.column_stack([rng.normal(150, 18, n), rng.normal(150, 18, n)])),
            ('Mye_Mono', ['CD68', 'CSF1R', 'CD14', 'CXCL9', 'CXCL10'], 45,
             lambda n: np.column_stack([rng.normal(150, 18, n), rng.normal(150, 18, n)])),
            ('CD4T_Tm', ['CD3E', 'CD4'], 45,
             lambda n: np.column_stack([rng.uniform(220, 380, n), rng.uniform(220, 380, n)])),
            ('CD8T_Tex', ['CD3E', 'CD8A', 'CD8B', 'LAG3', 'PDCD1', 'HAVCR2', 'TIGIT', 'TOX'], 30,
             lambda n: np.column_stack([rng.normal(150, 20, n), rng.normal(150, 20, n)])),
            ('T_NK_other', ['CD3E', 'CD8A'], 20,
             lambda n: np.column_stack([rng.uniform(220, 380, n), rng.uniform(0, 180, n)])),
        ]:
            xy = xy_fn(n_c)
            m = rng.poisson(0.5, size=(n_c, nG)).astype(np.int32)
            for g in mgs:
                m[:, g2i[g]] += rng.poisson(15, size=n_c)
            sp_rows_mat.append(sp.csr_matrix(m))
            for k in range(n_c):
                meta_rows.append(dict(cell=f'{pat}_{lab}_{k}', patient_key=pat, section_key=f'{pat}_S1',
                                      sample_key=pat, x=float(xy[k, 0]), y=float(xy[k, 1]), author_celltype=lab))
        # Parenchyma cells distributed across x in [50, 240] with hypoxia rising linearly with distance from x=40
        n_par = 180
        px = rng.uniform(50, 240, n_par)
        py = rng.uniform(0, 400, n_par)
        m = rng.poisson(0.5, size=(n_par, nG)).astype(np.int32)
        for g in ['EPCAM', 'CDH1', 'CA9']:
            m[:, g2i[g]] += rng.poisson(14, size=n_par)
        hyp_scale = np.clip((px - 40.0) / 15.0, 0.5, 16.0)
        for g in SPEC['layer3_programs']['Mal_Hypoxia']:
            m[:, g2i[g]] += rng.poisson(hyp_scale).astype(np.int32)
        sp_rows_mat.append(sp.csr_matrix(m))
        for k in range(n_par):
            meta_rows.append(dict(cell=f'{pat}_Par_{k}', patient_key=pat, section_key=f'{pat}_S1',
                                  sample_key=pat, x=float(px[k]), y=float(py[k]), author_celltype='Malignant'))

    X_sp = sp.vstack(sp_rows_mat, format='csr')
    mdf = pd.DataFrame(meta_rows)
    h5_path = tmp / 'synth_rcc.h5ad'
    with h5py.File(h5_path, 'w') as f:
        gx = f.create_group('X')
        gx.attrs['encoding-type'] = 'csr_matrix'
        gx.create_dataset('data', data=X_sp.data)
        gx.create_dataset('indices', data=X_sp.indices)
        gx.create_dataset('indptr', data=X_sp.indptr)
        gv = f.create_group('var')
        gv.attrs['_index'] = '_index'
        gv.create_dataset('_index', data=np.array(genes, dtype='S'))
        go = f.create_group('obs')
        go.attrs['_index'] = '_index'
        go.create_dataset('_index', data=np.array(mdf['cell'], dtype='S'))
        for c in ('patient_key', 'section_key', 'sample_key', 'author_celltype'):
            go.create_dataset(c, data=np.array(mdf[c], dtype='S'))
        f.create_dataset('obsm/spatial', data=mdf[['x', 'y']].to_numpy(dtype=np.float32))

    # 4. Run 10 -> 11 -> 12
    o = tmp / 'out'
    run([PY, HERE / '10_annotate_layered.py', '--panel', 'RCC_Xenium5K', str(s0), str(h5_path), str(o / 'annot'), '--threads', '2'])
    run([PY, HERE / '11_qc_and_agreement.py', '--panel', 'RCC_Xenium5K', str(h5_path), str(o / 'annot'), str(o / 'qc')])
    run([PY, HERE / '12_spatial_axis_validation.py', '--panel', 'RCC_Xenium5K', str(o / 'annot'), str(o / 'axis'), '--nperm', '500'])

    # 5. Assert all layered invariants + planted signals
    r10 = json.loads((o / 'annot' / 'annotate_receipt.json').read_text())
    r11 = json.loads((o / 'qc' / 'qc_receipt.json').read_text())
    r12 = json.loads((o / 'axis' / 'axis_validation_receipt.json').read_text())
    cells = pd.read_pickle(o / 'annot' / 'cells_layered_PRIVATE.pkl')
    assert 'Melanocytic_nonmalignant' not in set(cells.fine_label_raw), 'drop_ref_labels failed'
    assert 'T_NK_other' not in set(cells.fine_label_gated), 'S0 not_measurable rollback failed'
    assert r11['lineage_qc_gate_pass'] is True, r11
    assert r12['vascular_summary']['hypoxia_rho_median'] > 0.30, r12['vascular_summary']
    assert r12['vascular_summary']['ec_mural_excess_median'] > 0.05, r12['vascular_summary']
    imm_map = {r['pair']: r for r in r12['immune_summary']}
    assert imm_map['L3_CD4_CXCL13pos__vs__Mye_CXCL9_10pos']['excess_30um_median'] > 0.05, imm_map
    print('SPATIAL_SYNTHETIC_END_TO_END_PASSED', json.dumps(dict(
        r10_pred=r10['cells_predicted'], r11_qc=r11['lineage_qc_passed'],
        hypoxia_rho=r12['vascular_summary']['hypoxia_rho_median'],
        ec_mural=r12['vascular_summary']['ec_mural_excess_median'],
        cxcl13_mye_30um=imm_map['L3_CD4_CXCL13pos__vs__Mye_CXCL9_10pos']['excess_30um_median']
    )), flush=True)
finally:
    if not a.tmp_dir:
        shutil.rmtree(tmp, ignore_errors=True)
