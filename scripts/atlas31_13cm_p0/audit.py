import csv, sys, json
from pathlib import Path
from collections import defaultdict
base = Path(sys.argv[1])
def read(path):
    with open(path) as f:
        yield from csv.DictReader(f, delimiter='\t')
def index(path, *keys):
    out = {}
    for row in read(path):
        key = tuple(row[k] for k in keys)
        assert all(key) and key not in out
        out[key] = row
    return out
a,b = [index(p,'cm','subCluster') for p in
       ['covarnet_cluster_members.tsv',base/'cluster/members.tsv']]
t = index('c2_g46_member_coverage_audit.tsv','cm')
cms = sorted(k[0] for k in t)
assert cms == ['CM%02d'%i for i in range(1,14)]
assert set(cms)=={k[0] for k in a}=={k[0] for k in b}
units = defaultdict(set)
for r in read(base/'comm/pb_columns_cluster.tsv'):
    assert int(r['cells'])>=20 and r['unit']
    units[r['node']].add(r['unit'])
with open('members.tsv','x') as f, open('summary.tsv','x') as g:
    w,v = [csv.writer(h,delimiter='\t') for h in (f,g)]
    w.writerow('cm node snapshot server cache_units'.split())
    v.writerow('cm raw covered track_raw track_covered core groups common_units status'.split())
    for c in cms:
        diff = False
        core = []
        nodes = []
        for k in sorted(set(a)|set(b)):
            if k[0]!=c: continue
            n=k[1]
            x,y=[d.get(k,{}).get('weight','NA') for d in (a,b)]
            w.writerow([c,n,x,y,len(units[n])])
            diff |= 'NA' in (x,y) or float(x)!=float(y)
            if k in a:
                nodes.append(n)
                if float(x)>=.01: core.append(n)
        counts=[len(nodes),sum(bool(units[n]) for n in nodes)]
        old=[int(t[c,][s]) for s in ('n_members_raw','n_members_with_pb')]
        common=len(set.intersection(*(units[n] for n in core))) if core else 'NA'
        v.writerow([c,*counts,*old,len(core),len({a[c,n]['majorCluster'] for n in core}),
                    common,'review' if diff or counts!=old else 'consistent_counts_and_snapshot'])
assert len(open('summary.tsv').readlines())==14
json.dump(dict(cm=13,keys=len(set(a)|set(b))),open('COMPLETED.json','x'))
