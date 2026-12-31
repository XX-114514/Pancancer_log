"""Share of the 15 nearest UMAP neighbours that carry the same state, macro-averaged over states, against the share expected at random. usage: 05_label_mixing.py ROOT PANEL"""
import sys, types, numpy as np
from sklearn.neighbors import NearestNeighbors
src = open(sys.argv[1]+'/03_plot.py').read().split("if mode == 'list'")[0]; p = sys.argv[2]; sys.argv = ['x', sys.argv[1], 'adj', p]; exec(src)
T, d, _, _ = load(p); s = d.sample(min(len(d), 60000), random_state=0); xy, n = s[['umap1', 'umap2']].values, s.n.values
same = (n[NearestNeighbors(n_neighbors=16).fit(xy).kneighbors(xy, return_distance=False)[:, 1:]] == n[:, None]).mean(1); u, c = np.unique(n, return_counts=True)
print(p, len(u), round(float(same.mean()), 3), round(float(np.mean([same[n == k].mean() for k in u])), 3), round(float(((c/c.sum())**2).sum()), 3), sep='\t')
