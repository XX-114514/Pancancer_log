import sys, csv, time, urllib.request, os, re
tsv, out = sys.argv[1], sys.argv[2]
def get(url):
    for i in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'generic-client'}), timeout=60) as r:
                return r.read().decode('utf-8', 'replace')
        except Exception as e:
            err = str(e); time.sleep(2 + 2 * i)
    return 'ERROR ' + err
rows = [r for r in csv.DictReader(open(tsv), delimiter='\t') if r['auto_flag'] == 'to_screen']
for n, r in enumerate(rows):
    a = r['accession']
    for kind, url in [('series', f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={a}&targ=gse&form=text&view=brief'),
                      ('gsm', f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={a}&targ=gsm&form=text&view=brief'),
                      ('ftp', f'https://ftp.ncbi.nlm.nih.gov/geo/series/{a[:-3]}nnn/{a}/suppl/')]:
        p = os.path.join(out, f'{a}.{kind}.txt')
        if os.path.exists(p) and os.path.getsize(p) > 50 and not open(p).read(6) == 'ERROR ': continue
        open(p, 'w').write(get(url)); time.sleep(0.4)
    print(n, a, flush=True)
