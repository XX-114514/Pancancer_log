import csv, os, sys, collections
bad = collections.defaultdict(list); ok = 0; tot = 0
for r in csv.DictReader(open('manifest_v1.tsv'), delimiter='\t'):
    p = f"data/{r['accession']}/{r['file']}"; b = int(r['bytes'])
    if not os.path.exists(p): bad[r['accession']].append(('missing', r['file']))
    elif b > 0 and os.path.getsize(p) != b: bad[r['accession']].append(('size', r['file']))
    elif os.path.exists(p + '.aria2'): bad[r['accession']].append(('partial', r['file']))
    else: ok += 1; tot += os.path.getsize(p)
print('ok', ok, 'GB', round(tot / 1e9, 2), 'bad', sum(map(len, bad.values())))
for a, v in bad.items(): print(a, len(v), v[:3])
