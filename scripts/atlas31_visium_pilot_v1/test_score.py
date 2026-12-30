import sys,itertools,numpy as np,pandas as pd,scipy.sparse as sp
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent));from score_lib import *
V=Path(sys.argv[1]);base=Path(sys.argv[2]);n=0
fq=pd.read_csv(base/'inputs/frequency_PRIVATE.tsv',sep='\t',index_col=0);pool=list(fq.index);mem=pd.read_csv(base/'CM_results/CM_members_after_author_network_filter.tsv',sep='\t')
for s in sys.argv[3:]:
    o=V/'sections'/s;w=pd.read_csv(o/'author_weights60_PRIVATE.tsv',sep='\t');A=pd.read_csv(o/'author_CM_scores_PRIVATE.tsv',sep='\t').set_index(['cm','posterior','statistic']).author_score
    for post in ('means','q05'):
        a=pd.read_csv(o/f'{post}_abundance_PRIVATE.tsv.gz',sep='\t',index_col=0)[pool].values;G=sp.csr_matrix((w.weight,(w.i-1,w.j-1)),shape=(len(a),)*2);C,M=matrices(a,G)
        for cm,d in mem.groupby('cm'):
            k=[pool.index(x) for x in d.subCluster]
            for st,m,dr in (('colocalization',C,False),('aggregation',M,True)):
                v=score(m,k,dr);e=A[cm,post,st];assert (np.isnan(v) and pd.isna(e)) or abs(v-e)<1e-10,(s,post,cm,st,v,e);n+=np.isfinite(v)
print('V4 scores reproduced',n)
# synthetic edges: constants, singletons, brute force, pure groups, controls, categories
r=np.random.default_rng(1);a=r.random((80,6));a[:,5]=1;G=sp.csr_matrix(np.ones((80,80))/80);C,M=matrices(a,G);assert np.isnan(score(C,[0,5],False)) and np.isnan(score(C,[0],False)) and np.isnan(score(C,[0,1],False))
C,M=matrices(a[:,:5],G);P=list(itertools.combinations(range(5),2));bg=[C[i,j] for i,j in P if {i,j}&{0,1,2}];assert abs(score(C,[0,1,2],False)-np.mean(np.median([C[0,1],C[0,2],C[1,2]])>=np.array(bg)))<1e-12
t=Tier({'a':'g1','b':'g1','c':'g2','d':'g3','e':'g3'});W=dict(a=1,b=1,c=1,d=1,e=1);assert t.eligible(['a','b','c'],W)==(True,['g1','g2'],3,1.0) and not t.eligible(['a','c','d'],W)[0];assert not Tier(t.g,low=['c']).eligible(['a','b','c'],W)[0]
lin=dict(a='x',b='x',c='x',d='y',e='y');cs,N=controls('z',['a','b','d'],dict(a=3,b=2,d=1),lin);assert N==6 and len(cs)==5 and all(sorted(v.values())==[1,2,3] for _,v in cs) and ('a','b','d') not in [c[0] for c in cs]
assert [category(*x) for x in ((1,1,1),(1,1,-1),(1,0,0),(0,1,1),(1,np.nan,1))]==['BOTH_POSITIVE','DISCORDANT','BOTH_NONPOSITIVE','NOT_EVALUABLE','NOT_EVALUABLE'];print('PASS fixtures')
