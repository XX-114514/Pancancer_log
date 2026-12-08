#!/usr/bin/env python
"""Score pan-cancer malignant-cell programmes on integration_v2 and count states per unit.

Exploratory v1. Malignant cells = malignancy_v1 call 'malignant' present in integration_v2.
Score = mean of X (log-normalised) over programme genes; z-scored across malignant cells
within each source; state = argmax z if >= Z_MIN else Mal_unassigned.
"""
import sys, os, glob, json, time
import numpy as np, pandas as pd, zarr
from multiprocessing import Pool

ZARR, MALDIR, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
NPROC = int(sys.argv[4]) if len(sys.argv) > 4 else 24
BLOCK, Z_MIN = 50_000, 1.0

PROGRAMMES = {
 'Mal_Cycling': ['TOP2A','MKI67','CENPF','UBE2C','CCNB1','CDK1','BIRC5','TPX2','NUSAP1','CDC20','PTTG1','CCNB2',
                 'PCNA','MCM2','MCM3','MCM5','MCM7','TYMS','GINS2','FEN1','RRM2','CLSPN'],
 'Mal_Stress':  ['FOS','FOSB','JUN','JUNB','ATF3','EGR1','IER2','DUSP1','KLF6','HSPA1A','HSPA1B','DNAJB1','NR4A1','ZFP36','KLF4'],
 'Mal_Hypoxia': ['VEGFA','CA9','NDRG1','ADM','BNIP3','SLC2A1','ANGPTL4','EGLN3','P4HA1','PGK1','LDHA','ENO2','HILPDA','ERO1A','BNIP3L'],
 'Mal_IFN':     ['ISG15','IFI6','IFI27','IFIT1','IFIT3','MX1','OAS1','STAT1','IFI44L','IFI44','IFITM3','RSAD2','XAF1','LY6E','BST2'],
 'Mal_MHCII':   ['HLA-DRA','HLA-DRB1','HLA-DPA1','HLA-DPB1','HLA-DQA1','HLA-DQB1','CD74','HLA-DMA','HLA-DMB','CIITA'],
 'Mal_pEMT':    ['PDPN','LAMC2','LAMB3','LAMA3','TGFBI','ITGA3','ITGB6','SERPINE1','INHBA','TNC','MMP10','P4HA2','CDH13','VIM','SNAI2'],
 'Mal_Squamous':['KRT6A','KRT16','KRT17','SPRR1B','S100A8','S100A9','SFN','KRT13','SPRR3','IVL','KLK10','PI3','CSTA','SPRR1A','KRT5'],
 'Mal_UPR':     ['HSPA5','DDIT3','XBP1','HERPUD1','ATF4','SDF2L1','DNAJB9','PDIA4','HYOU1','MANF','CALR','SEL1L','TRIB3','ASNS','CHAC1'],
 'Mal_Metal':   ['MT1X','MT2A','MT1E','MT1G','MT1F','MT1M','MT1H','MT1A'],
}

def work(args):
    r0, r1, lut, nu, keep_rows = args
    X = zarr.open(ZARR, mode='r')['X']
    ptr = X['indptr'][r0:r1 + 1]
    lo, hi = int(ptr[0]), int(ptr[-1])
    out = np.zeros((r1 - r0, nu), dtype=np.float32)
    if hi > lo:
        idx = X['indices'][lo:hi]
        col = lut[idx]; k = np.flatnonzero(col >= 0); col = col[k]; del idx
        dat = X['data'][lo:hi][k]
        row = np.searchsorted(ptr[1:] - lo, k, side='right')
        np.add.at(out, (row, col), dat)
    return r0, out[keep_rows]

def main():
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    g = zarr.open(ZARR, mode='r')
    obs = g['obs']
    cell_id = pd.Index(obs['cell_id'][:].astype(str))
    def cat(k):
        a = obs[k]; return pd.Categorical.from_codes(a['codes'][:], a['categories'][:].astype(str))
    unit, source, cancer = cat('unit_id'), cat('source'), cat('analysis_main')
    n = len(cell_id)
    print('cells', n, flush=True)

    mal = np.zeros(n, dtype=bool); call_counts = {}
    for f in sorted(glob.glob(os.path.join(MALDIR, '*.tsv.gz'))):
        d = pd.read_csv(f, sep='\t', usecols=['cell_id', 'malignancy_call'], dtype=str)
        for k, v in d.malignancy_call.value_counts().items(): call_counts[k] = call_counts.get(k, 0) + int(v)
        ids = d.cell_id[d.malignancy_call == 'malignant']
        pos = cell_id.get_indexer(ids); mal[pos[pos >= 0]] = True
    print('malignancy_v1 calls', call_counts, '| malignant in integration_v2', int(mal.sum()), flush=True)

    genes = pd.Index(g['var'][g['var'].attrs['_index']][:].astype(str))
    union = sorted({x for v in PROGRAMMES.values() for x in v})
    present = [x for x in union if x in genes]
    missing = [x for x in union if x not in genes]
    lut = np.full(len(genes), -1, dtype=np.int32); lut[genes.get_indexer(present)] = np.arange(len(present), dtype=np.int32)
    print('programme genes', len(union), 'present', len(present), 'missing', missing, flush=True)

    tasks = [(r0, min(r0 + BLOCK, n), lut, len(present), mal[r0:min(r0 + BLOCK, n)]) for r0 in range(0, n, BLOCK)]
    parts = {}
    with Pool(NPROC) as p:
        for i, (r0, m) in enumerate(p.imap_unordered(work, tasks)):
            parts[r0] = m
            if i % 10 == 0: print('block', i, '/', len(tasks), round(time.time() - t0), 's', flush=True)
    E = np.vstack([parts[k] for k in sorted(parts)]); del parts
    rows = np.flatnonzero(mal); assert E.shape[0] == rows.size
    names = list(PROGRAMMES); pos = {x: i for i, x in enumerate(present)}
    S = np.column_stack([E[:, [pos[x] for x in PROGRAMMES[p] if x in pos]].mean(1) for p in names])
    src, un, ca = np.asarray(source)[rows], np.asarray(unit)[rows], np.asarray(cancer)[rows]

    # per-source gene detection (a gene never detected in a source is likely unmeasured there)
    det = pd.DataFrame(E > 0, columns=present).groupby(src).mean()
    det.round(4).to_csv(os.path.join(OUT, 'gene_detection_by_source.tsv'), sep='\t')
    Sdf = pd.DataFrame(S, columns=names)
    Sdf.groupby(src).mean().round(4).to_csv(os.path.join(OUT, 'raw_score_mean_by_source.tsv'), sep='\t')

    Z = np.zeros_like(S)
    for s in np.unique(src):
        m = src == s; x = S[m]; sd = x.std(0); sd[sd == 0] = np.nan
        Z[m] = np.nan_to_num((x - x.mean(0)) / sd, nan=0.0)
    top = Z.argmax(1); zmax = Z.max(1)
    state = np.where(zmax >= Z_MIN, np.asarray(names)[top], 'Mal_unassigned')

    cells = pd.DataFrame({'cell_id': cell_id[rows], 'unit_id': un, 'source': src, 'cancer': ca, 'state': state, 'zmax': zmax.round(3)})
    for i, p in enumerate(names): cells['z_' + p] = Z[:, i].round(3)
    cells.to_csv(os.path.join(OUT, 'malignant_cell_states_PRIVATE.tsv.gz'), sep='\t', index=False)
    counts = pd.crosstab(cells.unit_id, cells.state).reindex(columns=names + ['Mal_unassigned'], fill_value=0)
    counts.to_csv(os.path.join(OUT, 'malignant_state_counts_by_unit.tsv'), sep='\t')
    pd.DataFrame(Z >= Z_MIN, columns=names).groupby(un).mean().round(5).to_csv(os.path.join(OUT, 'malignant_positive_fraction_by_unit.tsv'), sep='\t')
    Sdf.groupby(un).mean().round(5).to_csv(os.path.join(OUT, 'raw_score_mean_by_unit.tsv'), sep='\t')
    um = cells.groupby('unit_id').agg(source=('source', 'first'), cancer=('cancer', 'first'), malignant_cells=('state', 'size'))
    allc = pd.Series(np.asarray(unit)).value_counts(); um['all_cells_integration_v2'] = allc.reindex(um.index).values
    um.to_csv(os.path.join(OUT, 'malignant_unit_summary.tsv'), sep='\t')
    summ = {'cells_integration_v2': n, 'malignancy_v1_calls': call_counts, 'malignant_in_integration_v2': int(mal.sum()),
            'units_with_malignant': int(um.shape[0]), 'programmes': PROGRAMMES, 'missing_genes': missing, 'z_min': Z_MIN,
            'state_counts': cells.state.value_counts().to_dict(), 'seconds': round(time.time() - t0)}
    json.dump(summ, open(os.path.join(OUT, 'scoring_summary.json'), 'w'), indent=1)
    print('SCORING_COMPLETE', json.dumps(summ['state_counts']), flush=True)

if __name__ == '__main__':
    main()
