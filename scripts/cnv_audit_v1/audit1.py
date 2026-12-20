import pandas as pd, numpy as np
d=pd.read_pickle("joined.pkl")
a=d.author_cell_type.astype(str).str.lower().str.strip()
mal={"tumor","cancer epithelial","malignant","malignant.cells","eoc"}
nor={"normal epithelial","normalepith","hepatocyte","acinar"}
imm=set(a[a.str.contains("t_cell|t-cell|t.cell|t cell|immune|macroph|myeloid|b_cell|b cell|b-cell|^b$|nk|monocyte|dendritic|plasma|neutroph|mast|treg|tfh",regex=True)].unique())
strom={"endothelial","endothelial_cells","endothelial.cells","stromal","fibroblasts","fibroblast","cafs","pvl","stellate"}
d["author"]=np.select([a.isin(mal),a.isin(nor),a.isin(imm),a.isin(strom)],["author_malignant","author_normal_parenchyma","author_immune","author_stromal"],"no_author")
d["cell_cnv"]=d.cnv_cell_positive.astype(str)
t=pd.crosstab(d.author,d.malignancy_call,margins=True); print(t.to_string()); t.to_csv("author_vs_call.tsv",sep="\t")
t2=pd.crosstab(d.author,d.cell_cnv,margins=True); print(t2.to_string()); t2.to_csv("author_vs_cellcnv.tsv",sep="\t")
# by source for author malignant / normal
s=d[d.author.isin(["author_malignant","author_normal_parenchyma"])]
bs=s.groupby(["source","oncotree_code","author"],observed=True).agg(n=("cell_id","size"),called_malignant=("malignancy_call",lambda x:(x=="malignant").mean()),cell_cnv_pos=("cell_cnv",lambda x:(x=="True").mean())).round(3)
print(bs.to_string()); bs.to_csv("author_by_source_private.tsv",sep="\t")
# candidate lineage leakage: candidate cells that scATOMIC calls immune/stromal
c=d[d.lineage.astype(str).str.startswith("candidate")]
p=c.scATOMIC_pred.astype(str)
immp=p.str.contains("T cell|B Cell|Macrophage|Monocyte|NK|Plasma|Dendritic|Mast|Neutrophil|Blood|CD4|CD8|Treg|cDC|pDC|B cell|T or NK",case=False,regex=True)
strp=p.str.contains("Fibroblast|Endothelial|Myofibro|Smooth|Pericyte|Stromal",case=False,regex=True)
c=c.assign(scat=np.select([immp,strp],["scATOMIC_immune","scATOMIC_stromal"],"scATOMIC_other"))
t3=pd.crosstab(c.scat,c.malignancy_call,margins=True); print(t3.to_string()); t3.to_csv("candidate_scatomic_lineage.tsv",sep="\t")
# cluster-level vs cell-level discordance
cand=d[d.infercnv_group.astype(str)=="observation"]
t4=pd.crosstab(cand.cnv_call.astype(str),cand.cell_cnv,margins=True); print(t4.to_string()); t4.to_csv("cluster_vs_cell_cnv.tsv",sep="\t")
dis=cand.assign(clpos=cand.cnv_call.astype(str)=="cnv_positive",cepos=cand.cell_cnv=="True").groupby("oncotree_code",observed=True).agg(n=("cell_id","size"),cluster_pos=("clpos","mean"),cell_pos=("cepos","mean"),cl_pos_cell_neg=("clpos",lambda x: 0)).round(3)
dis["cl_pos_cell_neg"]=cand.assign(v=(cand.cnv_call.astype(str)=="cnv_positive")&(cand.cell_cnv!="True")).groupby("oncotree_code",observed=True).v.mean().round(3)
dis["cl_neg_cell_pos"]=cand.assign(v=(cand.cnv_call.astype(str)!="cnv_positive")&(cand.cell_cnv=="True")).groupby("oncotree_code",observed=True).v.mean().round(3)
print(dis.sort_values("n",ascending=False).to_string()); dis.to_csv("cluster_vs_cell_by_cancer.tsv",sep="\t")
# control-cell positive rate (false positive rate on held-out reference) per unit
ctl=d[d.infercnv_group.astype(str)=="control"]
print("control cells",len(ctl),"cell positive frac",(ctl.cell_cnv=="True").mean())
d.to_pickle("joined2.pkl")
