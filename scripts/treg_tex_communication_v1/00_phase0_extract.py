"""Phase 0: descriptive extraction of Treg/Tex/DC rows from existing R4/K15 communication tables.
Read-only on inputs. No new tests. Usage: python 00_phase0_extract.py <CM_validation_root> <outdir>
"""
import sys, gzip, json, os
import numpy as np, pandas as pd

C, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
TREG, TEX = 'CD4T_Treg_FOXP3', 'CD8T_Tex_LAG3'
DC = ['Mye_mregDC_LAMP3', 'Mye_cDC1_CLEC9A', 'Mye_cDC2_CD1C']
FOCUS = [TREG, TEX] + DC
PAIRS = [(a, b) for a in FOCUS for b in FOCUS if not (a in DC and b in DC)]
# frozen axis genes (PREREG_axes_v1.md); used only to flag rows
AXIS = {'A1_IL2': {'IL2', 'IL2RA', 'IL2RB', 'IL2RG'}, 'A2_TGFB': {'TGFB1', 'TGFBR1', 'TGFBR2'},
        'A3_IL10': {'IL10', 'IL10RA', 'IL10RB'}, 'A4_IL35': {'EBI3', 'IL12A', 'IL12RB2', 'IL6ST'},
        'A5_adenosine': {'ENTPD1', 'NT5E', 'ADORA2A'}, 'A6_LGALS9': {'LGALS9', 'HAVCR2'},
        'B1_CTLA4': {'CTLA4', 'CD80', 'CD86', 'CD28'}, 'B2_CXCR3': {'CXCL9', 'CXCL10', 'CXCR3'},
        'B3_CCR4': {'CCL17', 'CCL22', 'CCR4'}, 'B4_CCR8': {'CCL1', 'CCL18', 'CCR8'},
        'C1_IFNG': {'IFNG', 'IFNGR1', 'IFNGR2'}, 'C2_TNF': {'TNF', 'TNFRSF1B'}, 'C3_CXCL13': {'CXCL13', 'CXCR5'}}
CMS = [f'CM{i:02d}' for i in range(1, 16)]

# 1. pair-level event counts and their rank among all ordered pairs
ps = pd.read_csv(f'{C}/communication_joint15_v2/pair_summary.tsv', sep='\t')
ps['rank_in_CM'] = ps.groupby('cm').joint15_events.rank(ascending=False, method='min')
ps['n_pairs_in_CM'] = ps.groupby('cm').joint15_events.transform('size')
ps['pct_in_CM'] = ps.groupby('cm').joint15_events.rank(pct=True)
sel = ps[[(a, b) in set(PAIRS) for a, b in zip(ps.source_identity, ps.target_identity)]]
sel.to_csv(f'{OUT}/phase0_pair_events_by_CM.tsv', sep='\t', index=False)
agg = sel.groupby(['source_identity', 'target_identity']).agg(
    n_CM=('cm', 'size'), events_median=('joint15_events', 'median'), events_min=('joint15_events', 'min'),
    events_max=('joint15_events', 'max'), pct_median=('pct_in_CM', 'median')).reset_index()
agg.to_csv(f'{OUT}/phase0_pair_events_summary.tsv', sep='\t', index=False)

# 2. LR-level: q<=.05 per CM for each focus pair, with interaction names and means
rows = []
for cm in CMS:
    q = pd.read_csv(f'{C}/communication_joint15_v2/{cm}_q_joint15.tsv.gz', sep='\t', index_col=0)
    mf = f'{C}/communication/{cm}/statistical_analysis_means_{cm}.txt'
    hdr = pd.read_csv(mf, sep='\t', nrows=0).columns
    cols = [f'{a}|{b}' for a, b in PAIRS if f'{a}|{b}' in q.columns]
    meta = ['id_cp_interaction', 'interacting_pair', 'gene_a', 'gene_b', 'partner_a', 'partner_b']
    m = pd.read_csv(mf, sep='\t', usecols=meta + [c for c in cols if c in hdr], index_col=0)
    for c in cols:
        d = pd.DataFrame({'q_joint15': q[c]})
        d['mean'] = m[c].reindex(d.index) if c in m else np.nan
        d['cm'] = cm; d['pair'] = c
        d = d.join(m[['interacting_pair', 'gene_a', 'gene_b', 'partner_a', 'partner_b']])
        rows.append(d.reset_index())
L = pd.concat(rows, ignore_index=True)
L['sig'] = L.q_joint15 <= 0.05
def axis_of(r):
    genes = set(str(r.interacting_pair).replace('complex:', '').replace('-', '_').split('_'))
    genes |= {str(r.gene_a), str(r.gene_b)}
    hit = [k for k, v in AXIS.items() if len(genes & v) >= 2 or (k == 'A1_IL2' and 'IL2' in genes and genes & {'IL2RA', 'IL2 receptor'})]
    return ';'.join(hit)
key = L.drop_duplicates('id_cp_interaction').set_index('id_cp_interaction')
axmap = key.apply(axis_of, axis=1)
L['axis'] = L.id_cp_interaction.map(axmap)
S = L.groupby(['pair', 'id_cp_interaction', 'interacting_pair', 'axis'], dropna=False).agg(
    n_CM_tested=('cm', 'size'), n_CM_sig=('sig', 'sum'), mean_of_means=('mean', 'mean')).reset_index()
S.to_csv(f'{OUT}/phase0_LR_by_pair.tsv.gz', sep='\t', index=False)
S[S.axis != ''].to_csv(f'{OUT}/phase0_LR_frozen_axes.tsv', sep='\t', index=False)
# specificity: is an interaction significant for the focus pair in all CMs (shared) vs some
spec = S.groupby('pair').agg(interactions=('id_cp_interaction', 'size'), sig_any=('n_CM_sig', lambda x: (x > 0).sum()),
                             sig_all15=('n_CM_sig', lambda x: (x == 15).sum()),
                             sig_1to14=('n_CM_sig', lambda x: ((x > 0) & (x < 15)).sum())).reset_index()
spec.to_csv(f'{OUT}/phase0_LR_sharing_summary.tsv', sep='\t', index=False)

# 3. patient-level differential LR: were Treg/Tex pairs in the denominator?
D = pd.read_csv(f'{C}/differential_LR_three_source_joint_v1/joint_tests.tsv.gz', sep='\t')
D['focus'] = [(a, b) in set(PAIRS) for a, b in zip(D.node1, D.node2)]
D['tested'] = D.p.notna()
nodes = sorted(set(D.node1) | set(D.node2))
dd = D[D.focus].groupby(['source', 'cm', 'mode', 'node1', 'node2']).agg(
    rows=('p', 'size'), tested=('tested', 'sum'), patients=('patients', 'max'), high=('high_patients', 'max'),
    low=('low_patients', 'max'), min_p=('p', 'min'), min_q=('q_three_source_all_tested_modes', 'min')).reset_index()
dd.to_csv(f'{OUT}/phase0_differential_LR_focus.tsv', sep='\t', index=False)
F = pd.read_csv(f'{C}/patient_LR_v1/all15_pair_feasibility.tsv', sep='\t')
F['focus'] = [(a, b) in set(PAIRS) for a, b in zip(F.node1, F.node2)]
ff = F[F.focus]
ff.to_csv(f'{OUT}/phase0_patient_LR_feasibility_focus.tsv', sep='\t', index=False)
summary = {
    'differential_LR_total_rows': int(len(D)), 'differential_LR_tested': int(D.tested.sum()),
    'differential_LR_nodes_present': nodes,
    'focus_rows': int(D.focus.sum()), 'focus_tested': int((D.focus & D.tested).sum()),
    'focus_TregTex_rows': int((((D.node1 == TREG) & (D.node2 == TEX)) | ((D.node1 == TEX) & (D.node2 == TREG))).sum()),
    'focus_TregTex_tested': int(((((D.node1 == TREG) & (D.node2 == TEX)) | ((D.node1 == TEX) & (D.node2 == TREG))) & D.tested).sum()),
    'focus_min_q': None if not (D.focus & D.tested).any() else float(D.loc[D.focus & D.tested, 'q_three_source_all_tested_modes'].min()),
    'feasibility_focus_rows': int(len(ff)), 'feasibility_focus_eligible': int(ff.eligible_patient_count_only.sum()),
    'feasibility_TregTex_eligible_by_source': ff[(ff.node1.isin([TREG, TEX])) & (ff.node2.isin([TREG, TEX])) & (ff.node1 != ff.node2)]
        .groupby('source').eligible_patient_count_only.sum().astype(int).to_dict(),
    'CMs_with_Treg_and_Tex_members_in_feasibility': sorted(ff[(ff.node1 == TREG) & (ff.node2 == TEX)].cm.unique().tolist()),
}
json.dump(summary, open(f'{OUT}/phase0_summary.json', 'w'), indent=1, ensure_ascii=False)
print(json.dumps(summary, indent=1, ensure_ascii=False))
print(agg.to_string()); print(spec.to_string())
print(S[S.axis != ''].sort_values(['axis', 'pair']).to_string())
