"""Run from repository root. Input is limited to aggregate tables."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.font_manager import FontProperties
import numpy as np
import pandas as pd

root = Path("runs/snapshots/20261223_panpairs")
z = pd.read_table(root/"cancers.tsv").query("mode=='main'")
s = pd.read_table(root/"primary.tsv").set_index("pair")
labels = {
    "CYCLE":"增殖  CD4 T × CD8 T",
    "HYPO":"缺氧相关  髓系 × 成纤维/壁细胞",
    "ISG_MC8":"ISG  髓系 × CD8 T",
    "ISG_ME":"ISG  髓系 × 内皮",
    "ISG_MF":"ISG  髓系 × 成纤维/壁细胞",
    "ISG_C8F":"ISG  CD8 T × 成纤维/壁细胞",
    "INFL":"炎症  髓系 × 成纤维/壁细胞",
    "REG_MCM":"TNFRSF9 Treg × MCM2 CD8 T",
    "CX_CHI":"CXCL13 CD4 T × CHIT1 髓系",
    "CX_HAV":"CXCL13 CD4 T × HAVCR2 CD8 T"}
a = z.pivot(index="pair", columns="code",values="rho").loc[list(labels)]
font = FontProperties(fname="/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
fig = plt.figure(figsize=(15.4,7.2))
ax = fig.add_axes([.245,.23,.607,.57])
cm = LinearSegmentedColormap.from_list("effects",["#b34621","#f8f6ee","#79c4b8","#005754"])
cm.set_bad("#e1e6eb")
im = ax.imshow(a, aspect="auto", cmap=cm,norm=TwoSlopeNorm(0,-.65,.9))
ax.set_xticks(range(a.shape[1]),a.columns,rotation=40,ha="left",rotation_mode="anchor",fontsize=9)
ax.xaxis.tick_top()
ax.set_yticks(range(len(a)),labels.values(),fontproperties=font,fontsize=12)
ax.tick_params(length=0,pad=8)
for sp in ax.spines.values():
    sp.set_visible(False)
for i,(k,row) in enumerate(a.iterrows()):
    for j,v in enumerate(row):
        ax.text(j,i,"–" if pd.isna(v) else f"{v:.2f}",ha="center",va="center",fontsize=10,
                color="white" if v>.63 or v<-.39 else "#162c36")
    r=s.loc[k]
    for x,txt in [(15.32,f"{r['mean']:.3f}"),(16.63,f"{r.positive}/{r.codes}")]:
        ax.text(x,i,txt,ha="center",va="center",weight="bold",color="#16554f",fontsize=12)
for x,txt in [(15.32,"均值"),(16.63,"正向")]:
    ax.text(x,-.86,txt,ha="center",fontproperties=font,fontsize=12)
for y in np.arange(.5,10):
    ax.axhline(y,color="white",lw=2)
fig.text(.032,.928,"Atlas31  v1.4    |    跨癌种的细胞状态共变",fontproperties=font,fontsize=23,color="#133845")
fig.text(.032,.14,"每格为同一来源、同一癌种内患者键的秩相关，按层样本量减一加权。右侧按癌种代码等权汇总。灰格为数据不足。",fontproperties=font,fontsize=12)
fig.text(.032,.075,"标志名指图谱中的细胞簇。相关反映样本间的比例变化，不能推断组织邻近或通讯。",fontproperties=font,fontsize=11,color="#526674")
fig.colorbar(im,cax=fig.add_axes([.68,.08,.265,.018]),orientation="horizontal",ticks=[-.6,-.3,0,.3,.6,.9])
fig.savefig(root/"panpairs.png",dpi=150)
