from stats17 import *
d=pd.read_csv(root/'samples_PRIVATE.tsv',sep='\t')
d['allA']=d.A/d.total
g=d.set_index(['zone','patient']).select_dtypes('number')
delta=g.loc['c']-g.loc['m']
def plot(z,x,y,title):
 v=z[[x,y]].dropna().rank()
 points=''.join(f'<circle cx="{30+240*(a-1)/(len(v)-1)}" cy="{177-145*(b-1)/(len(v)-1)}" r="5" fill="#087e83"/>' for a,b in v.values)
 return f'<svg viewBox="0 0 300 212"><text x="15" y="16">{title}</text><path d="M20 25V188H282" stroke="#82949c" fill="none"/>{points}<text x="23" y="205">低 → 高　患者秩　n={len(v)}</text></svg>'
html="""<!doctype html><meta charset=utf-8><meta name=viewport content="width=device-width, initial-scale=1"><title>T4.17 | CRC</title><style>body{max-width:1080px;margin:4% auto;padding:0 4%;font:16px/1.75 system-ui;color:#183549}h1,h2{line-height:1.35}h2{border-top:1px solid #bacbd0;padding-top:20px}b,a,summary{color:#086b70}aside{padding:15px;background:#edf6f5}svg{width:33%;font-size:12px}details{overflow:auto;margin:15px 0}summary{cursor:pointer}table{font:13px monospace;border-collapse:collapse;width:100%}td,th{padding:5px;border:1px solid #dae3e6}tr:nth-child(even){background:#f3f6fa}@media(max-width:680px){svg{width:100%}}</style>
<b>T4.17　·　CRC　/　2026-12-13　·　内部研究报告</b>
<h1>肿瘤中心的 Tex 样状态与 CXCL13⁺ CD4 共变，局部信号更接近多细胞炎症环境</h1>
<aside>患者层面可重复观察到辅助样关联。直接分支差值、同网格对照及蛋白批次分析仍有限。优先验证同一患者不同区域的分支组成及 HLA-DR 的细胞来源。暂不主张肿瘤直接呈递驱动 T 细胞分化。</aside>
<h2>01　从采集区域回到患者</h2>
<a href="https://doi.org/10.6019/S-BIAD2208">公开存档</a> · <a href="https://pubmed.ncbi.nlm.nih.gov/41529665/">原研究</a> · <a href="https://github.com/icbi-lab/crc-atlas/tree/main/analyses/60_Xenium_spatial">作者流程</a>
<p>19 区域共 4,513,027 个分割对象。18 个 H5 和 1 个替代 MTX 均核对条码及逐细胞基因总计。按作者多边形和最终名单排除重复的两份肿瘤组织和一份正常组织。转录本 ≥15、对照码字 &lt;2，名单内 3,720,548 个对象，剔除跨区重复条码的所有歧义记录并匹配发布注释，保留 3,704,981 个细胞。中心 c 15 份，边缘 m 和正常 n 各 11 份，15 位患者。没有重做图像分割。正常区仍有作者标为 Cancer cell 的细胞，不能按确诊恶性解释。</p>
<p>作者 T 细胞中 CD4 与 CD8A/B 互斥检出。A 为 CD4 中 CXCL13⁺ FOXP3 未检出，B 为 FOXP3⁺ CXCL13 未检出，双阳性保留在分母。中心 A 1,340、B 2,451、双阳性 236。A 中仅 18 个检出 CXCR5，掉零使 Tph 与 Tfh 不能严格区分。Tex 样为 CD8 中 PDCD1、HAVCR2、LAG3、ENTPD1 至少一个检出，严格版至少两个。CD74、CXCL9/10 只看转录本检出，均不等价于功能呈递。</p>
<h2>02　分支关联和患者内复核</h2>"""
c=d[d.zone=='c']
html+=plot(c,'Tex','helper','横 Tex 样　纵 A/CD4')+plot(c,'Tex','reg','横 Tex 样　纵 B/CD4')+plot(delta,'cancerL','allA','横 Δ肿瘤 CXCL9/10　纵 ΔA/全部')
html+="""<p>中心 CD8 ≥20 的 14 人中，Tex 样与 A/CD4 的 ρ=0.741，q=0.015。严格版 0.732，排除 A 细胞最多的两人后普通版 0.699。采集轮次内置换 P=0.0059。与 B/CD4 的 ρ=0.253。两者差 0.488，患者重抽样 10,000 次的 95% 区间 −0.167 至 1.188。边缘差 −0.191，区间跨零。不能据此断言分支互斥或区域反转。中心肿瘤 CD74 与 A/CD4 ρ=0.657，排除 PTPRC、CD68、CD14 任一阳性的肿瘤细胞后 0.643。</p>
<p>事后探索 11 对中心减边缘差值。肿瘤 CXCL9/10 阳性率变化与 A/全部细胞变化 ρ=0.800，非肿瘤对应值 0.791，两者 q=0.039。与 B/CD4 的变化 ρ=−0.782，但换 B/全部细胞后仅 −0.355。A/B 对数比的变化 ρ=0.636，q=0.101。全细胞占比也不是每平方毫米绝对密度。Tex 样与 A/CD4 的配对变化仅 0.173。</p>
<h2>03　空间定位能缩小到什么尺度</h2>
<p>中心 A 相对 B 在 30 µm 内的 CXCL9/10 阳性邻居比例中位差 +5.90 个百分点，11/11 同向，q=0.0059。再扣除 60–100 µm 环后 +3.41 点，q=0.029。限制到两者共存的 200 µm 网格后 +0.77 点，5/9 同向，q=0.539。正常组织 7/7 同向，边缘 7/9。局部背景与样本减少都可使结果改变。</p>
<p>按各自谱系作分母，中心近邻成纤维 +7.32 点，髓系 +9.75 点，肿瘤 +3.10 点，q 分别为 0.003、0.028、0.105。肿瘤近减远 q=0.041，同网格未重复。中心全部配体阳性细胞中肿瘤约 50%。CD8 邻居占比近减远有差异，CD8 内 Tex 样近邻差 +9.45 点仅 8 人，q=0.156。CD74 邻域差 q=0.695。证据指向区域共现，尚不足以指认直接接触。</p>
<h2>04　拆解共同 IFN 与蛋白来源</h2>
<p>既有 72 例 CRC 按来源及已知 MMR 分层，控制 Tex 后比较标准化 Tph 与 Treg 系数。MHC-II 差从 0.602 到仅控纯度和免疫含量的 0.608，加入 ISG、IFNG、MHC-I 这一组后为 0.305，全部调整并加入 CXCR3 配体后 0.240（−0.263 至 0.744）。配体对应联合差 0.066。逐一去来源 MHC-II 联合差 0.185–0.391。调整可能同时消去真实通路，无法识别中介方向。该分析与 T4.16 共享患者。</p>
<p>同项目 IMC 文件 714,757 个细胞、58 图像、37 个 patient 键，中心 28、边缘 30。以文件键为单位，未核实与论文入组人数差异，不与 Xenium 配对。每图 ≥100 肿瘤和 ≥20 常规 CD4 加 Treg 的中心 19 例，平均肿瘤 HLA-DR 对 log[(常规 CD4+0.5)/(Treg+0.5)] ρ=0.644，q=0.018。限定图内 Keratin 上半、CD45 下半肿瘤后 0.730，q=0.0047，留一 0.690–0.785。按文件名 TMA 分层后秩残差相关 0.459，置换 P=0.080。再控巨噬 HLA-DR 与肿瘤比例后 0.492，近似 P=0.104。边缘严格版 0.214。最近三肿瘤细胞、CD8 的 PD-1 和 CD39 未支持同一结论。IMC 无 CXCL13，常规 CD4 不能认作 Tph。</p>
<h2>05　外包决策与成本控制</h2>
<p><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC8772395/">Pelka 等，Cell</a> 已报道恶性与髓系 ISG/MHC-II、趋化因子及 CXCL13⁺ T 共同组织。<a href="https://www.mdpi.com/2072-6694/14/17/4092">转移性 CRC 多重成像研究</a> 已比较 HLA-DR、辅助及调节性 T 细胞与 APC 邻近。因此重做一般 HLA-DR 相关图价值有限。潜在增量在于同片区分上皮和髓系来源，检验同等 IFN 环境和 CD8 状态下，中心到边缘的 CD4 组成偏移是否仍与上皮 HLA-DR 有关。现有证据不支持首创声明。</p>
<p><b>建议仅询技术可行性，按 2+6 分段。</b> 优先现有合规配对 FFPE，先 2 例确认同片 RNA 与蛋白兼容、盲法病理分区和细胞归属。基础报价含 DAPI、panCK、CD45、HLA-DR、CD68、CD3、CD4、FOXP3 与 CXCL13 RNA，另报 CXCL9/10、CD8、PD-1、CD39 和 IFN 读出增量。缺 CD8 状态时只能验证 CD4 伙伴环境。相邻切片只作区域比较。要求单染、阴阳对照、批间桥接、图像、细胞坐标与掩膜、原始强度、失败重做条款，参考<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC7239569/">SITC 指南</a>。</p>
<p>再 6 例估计可评估率。建议每区 ≥500 肿瘤、≥100 CD4，记录两类各 ≥10 的比例；8 例中 ≥6 对通过技术质控才考虑扩展。稀有群不足时先增取面积，不能按阳性筛病例。正式研究保留生物学零值，按患者比较区域差及每 mm² 数量，记录 MMR、治疗、TLS 和批次。预先锁定上皮 HLA-DR 增量这一主检验。若仅共享炎症能够解释，转为多来源生态研究。功能因果需另行证据。</p>
<p><a href="https://research.bidmc.org/immunostaining-and-microscopy-core/fees">BIDMC 公开外部学术价</a> OPAL multiplex 列 US$952.50，标注 6 slides 条目 US$697.50，服务分析 US$91.50/小时。非本地报价，不能当作同片 RNA 联检单价。报价需拆分开发 F、每片 S、扫描和分析 A、复做 R，8 对分开上片按 (F+16S+A+R)/有效对数；同片覆盖中心和边缘按 8S。若有效率从 75% 降至 50%，单位有效成本上升 50%。在相同固定费用和覆盖下，若升级将有效对从 4 提升至 6，总价上浮低于 50% 才降低单对成本。暂缓大规模采购和全转录组外包。未向外部发送材料。</p>
<h2>06　完整统计表</h2>
<p>相关为 Spearman，主表近似 P，另列轮次内置换。A、B 各 ≥5，近邻每侧分母累计 ≥10，自身剔除，共享邻居按邻接次数计。匹配要求 ≥3 个有两组有效值的网格。空间按患者精确符号翻转秩检验，少于 5 位不检验。BH 按表内 family 分组，区域、半径和来源分开，未覆盖全部探索。paired.tsv 为事后 25 项同族置换，99,999 次。contrast 的区间是两相关系数之差。表内 density 为全细胞占比。所有去来源、门槛、批次和邻域结果均为敏感性分析。</p>"""
for name in ['qc','spatial','paired','contrast','influence','protein','sensitivity','partial','blocks']:
 v=pd.read_csv(name+'.tsv',sep='\t')
 html+=f'<details><summary>{name}.tsv · {len(v)} 行</summary>'+v.round(5).to_html(index=False,na_rep='—')+'</details>'
open('index.html','w').write(html)
