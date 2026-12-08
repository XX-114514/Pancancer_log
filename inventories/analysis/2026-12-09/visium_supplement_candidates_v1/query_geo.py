import json, time, urllib.parse, urllib.request, csv, sys
B = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
CANCERS = {
 'lung': 'lung adenocarcinoma OR lung squamous OR NSCLC OR "lung cancer"',
 'colorectal': 'colorectal OR colon cancer OR rectal cancer',
 'pancreatic': 'pancreatic ductal OR PDAC OR "pancreatic cancer"',
 'ovarian': 'ovarian cancer OR HGSOC OR "ovarian carcinoma"',
 'gastric': 'gastric cancer OR stomach adenocarcinoma',
 'liver': 'hepatocellular OR cholangiocarcinoma OR "liver cancer"',
 'prostate': 'prostate cancer OR prostate adenocarcinoma',
 'glioma': 'glioblastoma OR glioma',
 'head_neck': 'head and neck squamous OR oral squamous OR nasopharyngeal',
 'breast': 'breast cancer OR breast carcinoma',
 'kidney': 'renal cell carcinoma OR kidney cancer',
 'bladder': 'bladder cancer OR urothelial',
 'melanoma': 'melanoma',
 'skin_scc': 'cutaneous squamous OR basal cell carcinoma',
 'esophageal': 'esophageal',
 'cervical_endometrial': 'cervical cancer OR endometrial',
 'thyroid': 'thyroid carcinoma OR thyroid cancer',
}
def get(url):
    for i in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'generic-client'}), timeout=40) as r:
                return json.load(r)
        except Exception as e:
            time.sleep(2 + i)
    return None
rows = {}
for c, kw in CANCERS.items():
    term = f'(visium[All Fields]) AND "Homo sapiens"[Organism] AND gse[Entry Type] AND ({kw})'
    d = get(B + 'esearch.fcgi?db=gds&retmode=json&retmax=300&term=' + urllib.parse.quote(term))
    ids = d['esearchresult']['idlist'] if d else []
    print(c, d['esearchresult']['count'] if d else 'ERR', file=sys.stderr)
    time.sleep(0.5)
    for i in range(0, len(ids), 100):
        s = get(B + 'esummary.fcgi?db=gds&retmode=json&id=' + ','.join(ids[i:i + 100]))
        time.sleep(0.5)
        if not s: continue
        for u in s['result'].get('uids', []):
            r = s['result'][u]
            acc = r.get('accession')
            x = rows.setdefault(acc, dict(accession=acc, title=r.get('title', '')[:160], n_samples=r.get('n_samples'),
                                         pdat=r.get('pdat'), gpl=r.get('gpl', ''), pubmed=','.join(map(str, r.get('pubmedids', []))),
                                         summary=r.get('summary', '')[:400].replace('\t', ' ').replace('\n', ' '), query=[]))
            x['query'].append(c)
with open('geo_visium_candidates.tsv', 'w', newline='') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(['accession', 'query_cancers', 'n_samples', 'pdat', 'pubmed', 'title', 'summary'])
    for r in sorted(rows.values(), key=lambda r: (r['query'][0], -(r['n_samples'] or 0))):
        w.writerow([r['accession'], '|'.join(r['query']), r['n_samples'], r['pdat'], r['pubmed'], r['title'], r['summary']])
print(len(rows))
