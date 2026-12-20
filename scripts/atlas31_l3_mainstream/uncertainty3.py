"""L3 step: per-cell uncertainty and state columns for one group at the chosen resolution (ADR-0006; descriptive,
not a naming gate). Inputs: names_<group>.tsv (cluster -> l3_name, written after reviewing markers; first line
'# res=<value>'). Outputs <group>/l3_cells_private.pkl.
- nn_purity: share of 30 nearest neighbours (Harmony; reference = source-balanced subsample <= 300k) with the same name.
- oos_prob: out-of-source probability of the assigned name from a multinomial logistic regression on Harmony,
  5 folds grouped by source (train <= 150k cells per fold, source-balanced).
- confidence: high if both >= 0.7, low if either < 0.4, else medium.
- state: Cycling / ISG / Stress flags from the compartment's Prolif / ISG / Stress_HSP panels (score >= 0.5)."""
from base3 import *
from sklearn.neighbors import NearestNeighbors
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
c = sys.argv[1]; D = cdir(c)
obs = pd.read_pickle(D / 'obs.pkl'); n = len(obs); Z = load_emb(D, 'Harmony', n)
hdr = open(W / f'names_{c}.tsv').readline(); res = float(hdr.split('res=')[1])
nm = pd.read_csv(W / f'names_{c}.tsv', sep='\t', comment='#').set_index('cluster').l3_name
y = np.load(D / 'Harmony_leiden.npy')[:, RES.index(res)]
name = nm.reindex(y).values; assert pd.notna(name).all()
u, code = np.unique(name, return_inverse=True)
rng = np.random.default_rng(31); s = obs.source.values
def balanced(ix, total):
    parts = [rng.choice(j, min(len(j), max(200, total // max(1, len(np.unique(s[ix]))))), replace=False) for v in np.unique(s[ix]) for j in [ix[s[ix] == v]]]
    ix2 = np.concatenate(parts); return ix2 if len(ix2) <= total else rng.choice(ix2, total, replace=False)
ref = balanced(np.arange(n), 300000)
nn = NearestNeighbors(n_neighbors=31).fit(Z[ref])
pur = np.zeros(n, 'f')
for a_ in range(0, n, 100000):
    j = nn.kneighbors(Z[a_:a_ + 100000], return_distance=False)
    same = code[ref][j] == code[a_:a_ + 100000, None]
    self_hit = ref[j] == np.arange(a_, min(n, a_ + 100000))[:, None]
    pur[a_:a_ + 100000] = (same & ~self_hit).sum(1) / np.maximum(1, (~self_hit).sum(1))
prob = np.full(n, np.nan, 'f')
src_code = pd.factorize(s)[0]
for tr, te in GroupKFold(n_splits=min(5, len(np.unique(s)))).split(Z, code, src_code):
    t = balanced(tr, 150000)
    clf = LogisticRegression(max_iter=300, C=1.0).fit(Z[t], code[t])
    P = clf.predict_proba(Z[te]); cls = list(clf.classes_)
    col = np.array([cls.index(k) if k in cls else -1 for k in code[te]])
    prob[te] = np.where(col >= 0, P[np.arange(len(te)), col.clip(0)], 0)
conf = np.where((pur >= .7) & (prob >= .7), 'high', np.where((pur < .4) | (prob < .4), 'low', 'medium'))
S = panel_scores(c, D, obs)
st = []
for k, flag in (('Prolif', 'Cycling'), ('ISG', 'ISG'), ('B_ISG', 'ISG'), ('Stress_HSP', 'Stress')):
    if k in S: st.append(np.where(S[k].values >= .5, flag, ''))
state = pd.Series([','.join(sorted({x for x in t if x})) for t in zip(*st)] if st else [''] * n)
out = pd.DataFrame({'row': np.load(D / 'rows.npy'), 'group': c, 'l3_cluster': y, 'l3_name': name, 'l3_state': state.values,
                    'nn_purity': pur, 'oos_prob': prob, 'l3_confidence': conf})
out.to_pickle(D / 'l3_cells_private.pkl')
summ = out.groupby('l3_name').agg(cells=('row', 'size'), nn_purity=('nn_purity', 'median'), oos_prob=('oos_prob', 'median'),
                                   high=('l3_confidence', lambda x: (x == 'high').mean()), low=('l3_confidence', lambda x: (x == 'low').mean()))
summ.to_csv(D / 'l3_uncertainty_summary.tsv', sep='\t'); print(summ.round(3).to_string())
print(pd.crosstab(out.l3_name, out.l3_state).to_string())
print('PASS uncertainty3', c)
