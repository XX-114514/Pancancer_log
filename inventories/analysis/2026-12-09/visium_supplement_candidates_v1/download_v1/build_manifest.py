import sys, re, csv, json, urllib.parse, collections
tsv, d, out = sys.argv[1:4]
ESS = re.compile(r'(filtered_feature_bc_matrix|matrix\.mtx|barcodes|features|genes\.tsv|tissue_positions|scalefactors|hires|lowres|spatial\.tar|spatial\.zip|\.h5ad|\.h5$|\.h5\.gz$|positions|\.rds|\.tar\.gz$|\.zip$|\.csv\.gz$|\.txt\.gz$|\.tsv\.gz$|\.json|\.parquet)', re.I)
BIG = re.compile(r'(cloupe|\.tif|\.tiff|\.bam|\.svs|\.ndpi|\.czi|fiducials|detected_tissue|raw_feature_bc_matrix|molecule_info|\.btf|\.jpg|\.jpeg|\.png)', re.I)
D = {r['acc']: r for r in json.load(open(f'{d}/../digest.json'))}
rows = []; per = collections.Counter(); n = collections.Counter()
for r in csv.DictReader(open(tsv), delimiter='\t'):
    if r['verdict'] != 'recommend': continue
    a = r['accession']
    for l in open(f'{d}/{a}.filelist.txt', errors='replace'):
        f = l.rstrip('\n').split('\t')
        if f[0] != 'File': continue
        nm, s = f[1], int(f[3]); low = nm.lower()
        keep = (('hires' in low or 'lowres' in low) and not low.endswith(('.tif.gz', '.tiff.gz'))) or (not BIG.search(low) and ESS.search(low))
        if not keep: continue
        g = nm.split('_')[0]
        assert re.fullmatch(r'GSM\d+', g), nm
        url = f'https://ftp.ncbi.nlm.nih.gov/geo/samples/{g[:-3]}nnn/{g}/suppl/' + urllib.parse.quote(nm)
        rows.append((a, r['query_cancer'], g, nm, s, url)); per[a] += s; n[a] += 1
    for fn, sz in D[a]['series_files']:
        if fn == 'filelist.txt' or fn.endswith('_RAW.tar'): continue
        if sz[-1] == 'G' or BIG.search(fn.lower()): continue
        rows.append((a, r['query_cancer'], 'SERIES', fn, -1, f'https://ftp.ncbi.nlm.nih.gov/geo/series/{a[:-3]}nnn/{a}/suppl/' + urllib.parse.quote(fn)))
        n[a] += 1
with open(out, 'w') as f:
    f.write('accession\tcancer\tgsm\tfile\tbytes\turl\n')
    for x in rows: f.write('\t'.join(map(str, x)) + '\n')
print(len(rows), 'files', len(per), 'series', round(sum(per.values()) / 1e9, 2), 'GB')
print([a for a in per if n[a] < 3])
print(sorted(((round(v / 1e9, 2), a) for a, v in per.items()), reverse=True)[:8])
print([x[3] for x in rows if x[2] == 'SERIES'])
