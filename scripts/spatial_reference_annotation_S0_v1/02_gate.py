"""S0 step 2: measurability gate for one panel.

Usage: python 02_gate.py RUN_DIR PANEL_ID [--threads 8]
Reads RUN_DIR/reference and RUN_DIR/panels; writes RUN_DIR/gate/PANEL_ID/.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

import gate_lib as G

MIN_TX = {'NSCLC_MERFISH479': 20, 'NSCLC_OV_Xenium380': 20}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run')
    ap.add_argument('panel')
    ap.add_argument('--threads', type=int, default=8)
    a = ap.parse_args()
    R = Path(a.run)
    out = R / 'gate' / a.panel
    out.mkdir(parents=True, exist_ok=True)
    X = sp.load_npz(R / 'reference/ref_counts.npz').tocsr()
    genes = pd.Index([g.strip() for g in open(R / 'reference/ref_genes.txt')])
    obs = pd.read_csv(R / 'reference/ref_obs.tsv.gz', sep='\t', keep_default_na=False)
    ps = pd.read_csv(R / 'panels/panels_summary.tsv', sep='\t').set_index('panel').loc[a.panel]
    pg = [g.strip() for g in open(R / f'panels/{a.panel}.genes.txt')]
    depth = np.load(R / f'panels/{a.panel}.depth.npy')
    min_tx = MIN_TX.get(a.panel, 40)
    cols = genes.get_indexer([g for g in pg if g in genes])
    keep = ((obs.label != 'Malignant') | (obs.cancer == ps.atlas_cancer)).to_numpy()
    X, obs = X[keep][:, cols], obs[keep].reset_index(drop=True)
    rng = np.random.default_rng(G.SEED)
    info = dict(panel=a.panel, atlas_cancer=ps.atlas_cancer, min_tx=min_tx, panel_features=len(pg),
                genes_used=int(len(cols)), reference_cells=int(X.shape[0]),
                malignant_cells=int((obs.label == 'Malignant').sum()),
                malignant_sources=int(obs.source[obs.label == 'Malignant'].nunique()))

    def log(s):
        print(f'[{a.panel}] {s}', flush=True)

    # main: depth-matched
    Y, target, tot = G.thin(X, depth, min_tx, rng)
    after = np.asarray(Y.sum(1)).ravel()
    ok = after >= min_tx
    info.update(frac_reference_below_target=float((tot < target).mean()), dropped_below_min_tx=int((~ok).sum()),
                depth_after_p50=float(np.median(after[ok])), target_p50=float(np.median(target)))
    log(json.dumps(info, ensure_ascii=False))
    rounds, conf1, final, members = G.run_gate(G.normalise(Y[ok]), obs[ok].reset_index(drop=True), a.threads, log)
    pd.concat(rounds.values()).to_csv(out / 'rounds_metrics.tsv', sep='\t', index=False)
    conf1.to_csv(out / 'confusion_round1.tsv', sep='\t')
    final.to_csv(out / 'final_labels.tsv', sep='\t', index=False)
    members.to_csv(out / 'final_label_members.tsv', sep='\t', index=False)

    # secondary: panel genes at native depth, round 1 only (not used for the decision)
    ok2 = tot >= min_tx
    o2 = obs[ok2].reset_index(drop=True)
    pred = G.cv_predict(G.normalise(X[ok2]), o2.label.to_numpy().astype(object), o2.source.to_numpy(), a.threads)
    m2 = G.metrics(o2.label.to_numpy().astype(object), pred, o2.source.to_numpy())
    m2.to_csv(out / 'nodownsample_round1_metrics.tsv', sep='\t', index=False)

    r1 = rounds[1]
    nodes = r1[~r1.label.isin(G.PARENCHYMAL)]
    info.update(round1_nodes_pass=int(nodes.passes.sum()), round1_nodes=int(len(nodes)),
                round1_nodes_pass_nodownsample=int(m2[~m2.label.isin(G.PARENCHYMAL)].passes.sum()),
                rounds_run=int(max(rounds)), final_usable=int((final.status == 'usable').sum()),
                final_not_measurable=final.label[final.status != 'usable'].tolist())
    (out / 'summary.json').write_text(json.dumps(info, indent=1, ensure_ascii=False))
    log(json.dumps({k: info[k] for k in ['round1_nodes_pass', 'round1_nodes', 'round1_nodes_pass_nodownsample',
                                          'final_usable', 'final_not_measurable']}, ensure_ascii=False))
    log('GATE_DONE')


if __name__ == '__main__':
    main()
