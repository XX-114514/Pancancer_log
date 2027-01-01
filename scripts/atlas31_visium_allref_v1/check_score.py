"""Independent check of author_score.R; also writes member-pair values. usage: check_score.py MEMBERS NODES_TSV SECTION_DIR AUTHOR_TSV EDGES_OUT"""
import sys;from pathlib import Path;import numpy as np,pandas as pd,scipy.sparse as sp;from score_lib import matrices,score
m=pd.read_table(sys.argv[1]);nodes=sorted(pd.read_table(sys.argv[2]).iloc[:,0]);d=Path(sys.argv[3]);a=pd.read_table(d/'means_abundance_PRIVATE.tsv.gz',index_col=0)[nodes];w=pd.read_table(d/'weights60_PRIVATE.tsv.gz');n=len(a);C,M=matrices(a.values,sp.csr_matrix((w.weight,(w.i-1,w.j-1)),shape=(n,n)));r=pd.read_table(sys.argv[4],index_col='cm');e=0;E=[]
for cm,x in m.groupby('cm'):
    k=[nodes.index(y) for y in x.subCluster];e=max(e,abs(score(C,k,False)-r.colocalization[cm]),abs(score(M,k,True)-r.aggregation[cm]));E+=[(d.name,cm,nodes[i],nodes[j],C[i,j],M[i,j],M[j,i]) for t,i in enumerate(k) for j in k[t+1:]]
pd.DataFrame(E,columns='section cm label1 label2 spearman moran_12 moran_21'.split()).to_csv(sys.argv[5],sep='\t',index=False);assert e<1e-9,e;print('PASS',d.name,'max_abs_diff',e)
