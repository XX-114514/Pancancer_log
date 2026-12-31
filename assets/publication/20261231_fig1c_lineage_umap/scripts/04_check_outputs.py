"""Independent check of the written files (reads SVG/PDF/PNG and tables, not the plotting code). usage: 04_check_outputs.py ROOT"""
import sys, re, glob, json, subprocess, struct
from pathlib import Path
import pandas as pd
W = Path(sys.argv[1]); M = pd.read_csv(W/'source_data/cell_state_mapping.tsv', sep='\t', keep_default_na=False); bad = []; res = []
def texts(svg): return [re.sub(r'<[^>]+>', '', t).strip() for t in re.findall(r'<text[^>]*>(.*?)</text>', svg, re.S)]
for r in sorted(glob.glob(str(W/'source_data/receipt_*.json'))):
    q = json.load(open(r)); co, lin, tag = q['cohort'], q['lineage'], q['panel'].replace('ICI_', ''); D = W/'Figure1C'/co/lin
    t = pd.read_csv(W/f'source_data/panel_{co}_{tag}.tsv', sep='\t', keep_default_na=False); want = sorted(map(int, t.display_number)); s = {k: open(D/f'{tag}_{k}.svg').read() for k in ('umap', 'umap_notitle', 'legend', 'combined')}
    L = texts(s['legend']); names = [x for x in L if re.fullmatch(r'[A-Za-z0-9]+_\d\d.*', x)]; nums = sorted(int(x) for x in L if x.isdigit())
    def pt(v): return re.findall(r'#[0-9a-f]{6}', v.lower())
    legcol = [c.upper() for c in re.findall(r'fill: (#[0-9a-f]{6})', s['legend'])]
    U = texts(s['umap_notitle']); lab = pd.Series([int(x) for x in U if x.isdigit()]).value_counts()
    c = dict(names=sorted(names) == sorted(t.display_name), legend_numbers=nums == want, colors=set(t.hex_color) <= set(legcol), umap_numbers=all(lab.get(n, 0) >= 1 for n in want), unique=t.display_number.is_unique and t.hex_color.is_unique, every_state_has_cells=(t.n_cells_plotted.astype(int) > 0).all(), label_overlap=not q['label_overlaps'], inside=q['labels_inside'], notitle=len(texts(s['umap']))-len(U) in (1, 2, 3), files=all((D/f'{tag}_{k}.{x}').stat().st_size > 5000 for k in s for x in ('pdf', 'svg', 'png')))
    f = subprocess.run(['pdffonts', D/f'{tag}_combined.pdf'], capture_output=True, text=True).stdout; c['pdf_truetype'] = 'Type 3' not in f and 'TrueType' in f
    h = open(D/f'{tag}_combined.png', 'rb').read(40000); i = h.find(b'pHYs'); c['png_600dpi'] = abs(struct.unpack('>I', h[i+4:i+8])[0]*.0254-600) < 1
    c = {k: bool(v) for k, v in c.items()}; res.append(dict(panel=f'{co}_{tag}', **c)); bad += [f'{co}_{tag}:{k}' for k, v in c.items() if not v]
j = M[M.shared_number.astype(str) == 'True'].groupby(['major_lineage', 'display_number']); assert all(len(g) == 2 and g.hex_color.nunique() == 1 and g.display_name.nunique() == 1 for _, g in j)
g = M.groupby(['major_lineage', 'display_number']); assert (g.display_name.nunique() == 1).all() and (g.hex_color.nunique() == 1).all()
pd.DataFrame(res).to_csv(W/'source_data/output_checks.tsv', sep='\t', index=False); print(pd.DataFrame(res).to_string()); print('FAILED', bad or 'none', '| shared states', len(j))
