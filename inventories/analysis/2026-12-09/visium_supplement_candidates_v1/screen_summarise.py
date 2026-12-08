import sys, os, re, csv, collections, json
tsv, d, out = sys.argv[1:4]
rows = [r for r in csv.DictReader(open(tsv), delimiter='\t') if r['auto_flag'] == 'to_screen']
def samples(txt):
    cur = None
    for l in txt.splitlines():
        if l.startswith('^SAMPLE'):
            cur = collections.defaultdict(list); yield cur
        elif cur is not None and l.startswith('!Sample_') and ' = ' in l:
            k, v = l[8:].split(' = ', 1); cur[k].append(v)
res = []
for r in rows:
    a = r['accession']; p = os.path.join(d, a + '.gsm.txt')
    if not os.path.exists(p): continue
    ss = list(samples(open(p).read()))
    ser = open(os.path.join(d, a + '.series.txt')).read() if os.path.exists(os.path.join(d, a + '.series.txt')) else ''
    ftp = open(os.path.join(d, a + '.ftp.txt')).read() if os.path.exists(os.path.join(d, a + '.ftp.txt')) else ''
    files = re.findall(r'<a href="([^"/][^"]*)">[^<]*</a>\s+[\d-]+ [\d:]+\s+([\d.]+[KMGT]?)', ftp)
    def isvis(s):
        t = ' '.join(sum(s.values(), [])).lower()
        hd = 'visium hd' in t or 'visiumhd' in t or 'visium_hd' in t
        return ('hd' if hd else 'vis') if ('visium' in t or 'space ranger' in t or 'spaceranger' in t) else 'no'
    kinds = collections.Counter(isvis(s) for s in ss)
    vs = [s for s in ss if isvis(s) != 'no']
    C = lambda key, S: collections.Counter(v for s in S for v in s.get(key, [])).most_common(8)
    chars = collections.defaultdict(set)
    for s in vs:
        for c in s.get('characteristics_ch1', []):
            if ': ' in c:
                k, v = c.split(': ', 1); chars[k.lower()].add(v)
    ext = collections.Counter()
    for s in vs:
        for k, v in s.items():
            if k.startswith('supplementary_file'):
                for f in v:
                    f = f.lower().split('/')[-1]
                    m = re.search(r'(tissue_positions[^.]*|scalefactors[^.]*|spatial|filtered_feature_bc_matrix|raw_feature_bc_matrix|barcodes|matrix|features|hires|lowres|image)?[^_]*?((\.[a-z0-9]+){1,2})$', f)
                    ext[(m.group(1) or '') + m.group(2) if m else f] += 1
    res.append(dict(acc=a, cancer=r['query_cancers'], title=r['title'], n_gsm=len(ss), kinds=dict(kinds),
        organism=C('organism_ch1', ss), platform=C('platform_id', ss), strategy=C('library_strategy', ss),
        source=C('source_name_ch1', vs), chars={k: (len(v), sorted(v)[:6]) for k, v in chars.items()},
        titles=[s['title'][0] for s in vs][:10], gsm_files=ext.most_common(10), series_files=files[:12],
        coords=('yes' if any(('tissue_positions' in k or k.startswith('spatial')) for k in ext) else ('tar?' if any(k.endswith('.tar.gz') or k.endswith('.zip') or k.endswith('.h5ad') or k.endswith('.rds') or '.rds' in k for k in ext) else 'no')),
        relation=re.findall(r'!Series_relation = (.*)', ser)[:6],
        design=' '.join(re.findall(r'!Series_overall_design = (.*)', ser))[:500]))
json.dump(res, open(out, 'w'), indent=0)
print(len(res))
