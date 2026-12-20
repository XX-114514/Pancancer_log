"""Apply the pre-registered gates of SPEC_FULL.md sections 3.1-3.2 to one design, on the paper's
own activity definition: H with each sample's column normalised to sum 1 (sample_CM_activity.tsv).

The stage-1 evaluation used raw H, and column-normalising is not a monotone transform across
samples, so the coverage correlations are recomputed here rather than carried over.

Gate A (seed stability): best_cosine min < 0.90 OR top15 overlap min < 12 -> unstable.
Gate B (coverage artefact): max |Spearman rho| with any coverage PC >= 0.4 -> artefact.
A module passes only if neither fires. No module result is interpreted here.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

W = Path('<PANCANCER_DATA4>/atlas31_l3_figures_20261220/covarnet')
COS_MIN, OVERLAP_MIN, COV_MAX = 0.90, 12, 0.40


def eta2(values: np.ndarray, groups: pd.Series) -> float:
    """Variance explained by a categorical factor: between-group SS over total SS."""
    ok = groups.notna().values
    v, g = values[ok], groups[ok]
    if len(v) < 3 or g.nunique() < 2:
        return float('nan')
    grand = v.mean()
    between = sum(len(v[g.values == k]) * (v[g.values == k].mean() - grand) ** 2 for k in g.unique())
    total = ((v - grand) ** 2).sum()
    return float(between / total) if total > 0 else float('nan')


def gate(design: str) -> pd.DataFrame:
    d = W / design
    act = pd.read_csv(d / 'assemble' / 'sample_CM_activity.tsv', sep='\t', index_col=0)
    cov = pd.read_csv(d / 'coverage' / 'coverage_pcs.tsv', sep='\t', index_col=0)
    meta = pd.read_csv(d / 'unit_meta.tsv', sep='\t').set_index('unit')
    units = act.index.intersection(cov.index).intersection(meta.index)
    assert len(units) == len(act), (design, len(units), len(act))
    act, cov, meta = act.loc[units], cov.loc[units], meta.loc[units]

    refit = d / 'export' / 'seed_refit_matches.tsv'
    # long format, one row per seed x CM; the gate needs the worst seed per CM
    seed = (pd.read_csv(refit, sep='\t').groupby('cm')[['best_cosine', 'top15_overlap']].min()
            if refit.exists() else None)

    rows = []
    for cm in act.columns:
        a = act[cm].values
        rs = {pc: float(spearmanr(a, cov[pc].values).statistic) for pc in cov.columns}
        row = {'design': design, 'cm': cm,
               'eta2_source': round(eta2(a, meta.source), 4),
               'eta2_oncotree': round(eta2(a, meta.oncotree), 4),
               'max_abs_cov_pc_r': round(max(abs(v) for v in rs.values()), 4),
               **{f'r_{k}': round(v, 4) for k, v in rs.items()}}
        if seed is not None and cm in seed.index:
            row['seed_cosine_min'] = round(float(seed.at[cm, 'best_cosine']), 4)
            row['seed_top15_overlap_min'] = int(seed.at[cm, 'top15_overlap'])
            row['gate_seed_unstable'] = bool(row['seed_cosine_min'] < COS_MIN or
                                             row['seed_top15_overlap_min'] < OVERLAP_MIN)
        else:
            row['seed_cosine_min'] = row['seed_top15_overlap_min'] = None
            row['gate_seed_unstable'] = None
        row['gate_coverage_artefact'] = bool(row['max_abs_cov_pc_r'] >= COV_MAX)
        row['passes_both_gates'] = (row['gate_seed_unstable'] is False) and not row['gate_coverage_artefact']
        rows.append(row)
    return pd.DataFrame(rows)


def main() -> None:
    designs = sys.argv[1:] or ['main', 's_deep']
    out = pd.concat([gate(x) for x in designs], ignore_index=True)
    dest = W / 'PROVISIONAL_gate_table.tsv'
    out.to_csv(dest, sep='\t', index=False)
    passed = out[out.passes_both_gates]
    (W / 'PROVISIONAL_gate_summary.json').write_text(json.dumps({
        'provisional': True,
        'note': 'Full run executed unsupervised; not a cited result until the user reviews it.',
        'gates': {'seed_cosine_min': COS_MIN, 'seed_top15_overlap_min': OVERLAP_MIN,
                  'coverage_abs_rho_max': COV_MAX},
        'activity_definition': 'H with each sample column normalised to sum 1 (the paper definition)',
        'designs': designs,
        'n_modules': int(len(out)),
        'n_seed_unstable': int(out.gate_seed_unstable.fillna(False).sum()),
        'n_coverage_artefact': int(out.gate_coverage_artefact.sum()),
        'passed': [f'{r.design}:{r.cm}' for r in passed.itertuples()],
    }, indent=2))
    print(out.to_string(index=False))
    print('\nPASSED BOTH GATES:', ', '.join(f'{r.design}:{r.cm}' for r in passed.itertuples()) or 'none')


if __name__ == '__main__':
    main()
