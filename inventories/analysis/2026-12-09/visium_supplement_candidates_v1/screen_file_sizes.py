import sys, re, os, collections
ESS = re.compile(r'(filtered_feature_bc_matrix|matrix\.mtx|barcodes|features|genes\.tsv|tissue_positions|scalefactors|hires|lowres|spatial\.tar|spatial\.zip|\.h5ad|\.h5$|\.h5\.gz$|positions|\.rds|\.tar\.gz$|\.zip$|\.csv\.gz$|\.txt\.gz$|\.tsv\.gz$|\.json|\.parquet)', re.I)
BIG = re.compile(r'(cloupe|\.tif|\.tiff|\.bam|\.svs|\.ndpi|\.czi|fiducials|detected_tissue|raw_feature_bc_matrix|molecule_info|\.btf|\.jpg|\.jpeg|\.png)', re.I)
XY = re.compile(r'(tissue_positions|spatial\.tar|spatial\.zip|positions|spatial)', re.I)
for l in open(sys.argv[1]):
    if l.startswith('#'): continue
    a, c, v, n, note = l.rstrip('\n').split('\t')
    if v == 'X': continue
    p = f'{sys.argv[2]}/{a}.filelist.txt'
    if not os.path.exists(p): print(a, c, v, n, 'NO_FILELIST'); continue
    tot = ess = 0; xy = 0; gsm = set(); gxy = set(); pat = collections.Counter()
    for r in open(p, errors='replace'):
        f = r.rstrip('\n').split('\t')
        if f[0] != 'File': continue
        nm, s = f[1], int(f[3]); tot += s
        g = nm.split('_')[0]; gsm.add(g)
        low = nm.lower()
        key = re.sub(r'^GSM\d+_', '', nm); pat[re.sub(r'.*?((tissue_positions[^.]*|scalefactors[^.]*|filtered_feature_bc_matrix|raw_feature_bc_matrix|matrix|barcodes|features|spatial|hires[^.]*|lowres[^.]*|cloupe)?(\.[A-Za-z0-9]+){1,2})$', r'\1', key)[-40:]] += 1
        if XY.search(low) and not re.search(r'spatial_enrichment', low): gxy.add(g)
        if (low.endswith('hires_image.png.gz') or low.endswith('lowres_image.png.gz') or 'hires' in low or 'lowres' in low) and not low.endswith(('.tif.gz', '.tiff.gz')): ess += s
        elif BIG.search(low): pass
        elif ESS.search(low): ess += s
    print(f"{a} {c} {v} n={n} gsm={len(gsm)} xy_gsm={len(gxy)} total={tot/1e9:.2f}G essential={ess/1e9:.2f}G | {dict(pat.most_common(7))}")
