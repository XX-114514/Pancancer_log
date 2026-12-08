#!/usr/bin/env python
"""Append malignant-state frequencies (within malignant cells of a unit) to the R4 author-zero TME frequency table."""
import sys, os, json
import numpy as np, pandas as pd
r4_freq, r4_meta, mal_counts, out = sys.argv[1:5]
MIN_MAL = int(sys.argv[5]) if len(sys.argv) > 5 else 50
F = pd.read_csv(r4_freq, sep='\t', index_col=0)
major = F.pop('majorCluster')
units = F.columns.str.replace('^unit:', '', regex=True)
C = pd.read_csv(mal_counts, sep='\t', index_col=0, dtype={'unit_id': str}); C.index = C.index.astype(str)
tot = C.sum(1)
meta = pd.read_csv(r4_meta, sep='\t', dtype=str).set_index('sampleID')
assert units.is_unique and set(units) == set(meta.index)
nmal = tot.reindex(units).fillna(0).astype(int)
defined = nmal.values >= MIN_MAL
M = (C.div(tot, axis=0)).reindex(units).T          # state x unit
M.columns = F.columns
info = {'r4_units': int(len(units)), 'units_with_any_malignant': int((nmal > 0).sum()), 'min_malignant_cells': MIN_MAL,
        'units_malignant_defined': int(defined.sum())}
for name, keep, zero_undefined in [('tumor_units', defined, False), ('all_units_author_zero', np.ones(len(units), bool), True)]:
    m = M.copy()
    if zero_undefined: m.loc[:, ~defined] = 0.0
    X = pd.concat([F.loc[:, keep], m.loc[:, keep]])
    mj = pd.concat([major, pd.Series('Malignant', index=m.index)])
    rng = X.max(1) - X.min(1)
    dropped = rng.index[rng <= 0].tolist()
    X = X.drop(index=dropped); mj = mj.drop(index=dropped)
    assert np.isfinite(X.values).all() and (X.values >= 0).all()
    d = os.path.join(out, name); os.makedirs(d, exist_ok=True)
    o = X.copy(); o.insert(0, 'majorCluster', mj)
    o.to_csv(os.path.join(d, 'frequency.tsv'), sep='\t')
    u = meta.loc[units[keep]].copy(); u['malignant_cells'] = nmal.values[keep]; u['malignant_defined'] = defined[keep]
    u.to_csv(os.path.join(d, 'unit_metadata.tsv'), sep='\t')
    info[name] = {'units': int(keep.sum()), 'nodes': int(X.shape[0]), 'dropped_constant_nodes': dropped,
                  'sources': int(u.source.nunique()), 'cancers': int(u.cancer.nunique())}
json.dump(info, open(os.path.join(out, 'frequency_summary.json'), 'w'), indent=1)
print(json.dumps(info, indent=1))
