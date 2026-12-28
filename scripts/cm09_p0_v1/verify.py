import csv,itertools,os
from pathlib import Path
root=Path(__file__).resolve().parents[2]
def read(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
M=[x for x in read(root/'runs/snapshots/20261222_v14/covarnet_cluster_members.tsv') if x['cm']=='CM09']
L=read(root/'releases/atlas31_L4_v1.4/atlas31_L4_v1.4.tsv')
for prefix in ['','A2_']:
    D=read(prefix+'edges.tsv')
    T=read(prefix+'triangles.tsv')
    G=read(prefix+'mapping.tsv')
    assert len(D)==len({(x['i'],x['j'],x['stage']) for x in D})==240 and len(T)==180
    for k in '012':
        b=[x for x in D if x['stage']==k]
        assert len(b)==80
        for p in ['perm','gene']:
            b.sort(key=lambda x:float(x['p_'+p] or 1))
            q=1
            for i in range(79,-1,-1):
                q=min(q,float(b[i]['p_'+p] or 1)*80/(i+1))
                assert abs(q-float(b[i]['q_'+p]))<1e-8
        print(prefix,k,[(x['i'],x['j']) for x in b if x['passed']=='True'])
    for row in M:
        l,=[x for x in L if x['l4_name']==row['subCluster'] and x['group']==row['majorCluster']]
        assert l['l4_main_analysis']=='1'
        g,=[x for x in G if x['rank']==row['rank_in_factor']]
        assert row['subCluster'].split('_')[-1] in (g['measured']+','+g['missing']).split(',')
        row.update(cluster_key=l['cluster_key'],marker_support=l['marker_support'],top_source_share=l['top_source_share'],parent=g['parent'])
        row[prefix.rstrip('_') or 'A1']=g['evaluable']
with open('members.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(M[0]),delimiter='\t',lineterminator='\n')
    w.writeheader()
    w.writerows(M)
