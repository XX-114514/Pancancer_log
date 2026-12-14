from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import norm
def read(name):return pd.read_table(name+'.tsv')
def tbl(x):return '<div>'+x.to_html(index=False,border=0,float_format=lambda x:f'{x:.3g}')+'</div>'
x=read('data_context')
e=read('spatial')
assert len(read('coverage'))==19 and not read('coverage')[['HLA-DRA','HLA-DRB1']].values.any()
assert x.query("mode=='CRC'").shape[0]==19 and len(e)==24
s="""<!doctype html><html lang="zh"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>T4.16｜双伙伴环境与外包决策</title><style>body{font:16px/1.75 system-ui;color:#18334a;max-width:980px;margin:40px auto;padding:0 18px}h2,a{color:#00746a}h2{margin-top:38px}aside{background:#eaf5f3;border-left:4px solid #00746a;padding:18px}strong{color:#a24a15}table{border-collapse:collapse;font-size:14px}td,th{padding:7px 10px;text-align:right;border-bottom:1px solid #d7e3ed}div{overflow:auto}svg{vertical-align:middle}input{width:100px;padding:6px}label{display:inline-block;margin:8px}summary{cursor:pointer} @media print{tr,aside{break-inside:avoid}}</style>
T4.16　 /　2026.12.13　 /　内部研究与采购评估
<h1>CRC 双伙伴环境：哪里值得增加组织证据？</h1>
<aside>先询价，不直接启动大队列。患者层面的首选验证是肿瘤上皮 HLA-DR 与两类 CD4 表型的相对丰度。近邻偏好只作探索。没有临床样本或已批准的预算假设。<br><a href="RFQ.html">打开中英文询价草案</a>　<a href="#pilot">试点及停止规则</a>　<a href="#cost">样本量与费用计算</a></aside>
<h2>1　从共同富集走向不同的组织环境</h2>
<p>沿用 T4.15 的 CRC 72 人。19 个结局逐一拟合，按来源中心化并标准化，同时放入 Tex、Tph、Treg 与来源固定效应，检验 βTph−βTreg。差值为正表示在相同 Tex 和另一伙伴水平下，结局与 Tph 的标准化斜率更高。与 T4.13 的相关差及交互不是同一估计量。横线是 HC3 95% 区间，q 为同一模型下 19 项 BH 校正。细胞节点均为谱系内比例，未捕获的谱系按缺失处理。</p><div><table><tr><th>环境指标</th><th>n</th><th>−1.3　　　 0　　　 +1.3</th><th>差值</th><th>P</th><th>q</th></tr>"""
for i in x.query("mode=='CRC'").sort_values('diff',ascending=False).itertuples():
 c='#00746a' if i.diff>0 else '#935023'
 s+=f'<tr><td>{i.feature}</td><td>{i.n}</td><td><svg width="270" height="22"><path d="M135 0V22" stroke="#aaa"/><path d="M{135+i.low*100} 11H{135+i.high*100}" stroke="{c}" stroke-width="3"/><circle cx="{135+i.diff*100}" cy="11" r="4.5" fill="{c}"/></svg></td><td>{i.diff:.3f}</td><td>{i.p:.3g}</td><td>{i.q:.3g}</td></tr>'
s+='''</table></div>
<p><strong>没有一项 q&lt;0.05。</strong> MHC-II 和恶性伪 bulk 中 CXCL9/10/11 的均值（CXCR3L）排在前两位。B_GC_RGS13 指生发中心样 B 在 B 细胞中的比例，不能解释为 TLS 数量。CIITA、cDC1、LAMP3 DC、髓系、炎性 CAF 与内皮不足以构成独立的 Treg 特异环境。CXCR3L 缺乏与清理版 MHC-II 完全一致的污染校正，优先做区室定位。</p>
<h3>结论对模型的依赖</h3>'''
s+=tbl(x[x.feature.isin(['MHCII','CXCR3L'])][['mode','feature','n','diff','low','high','q']])
s+='''<p>排除治疗队列后 59 人方向保持。逐来源剔除时 MHC-II 差值 0.674–0.781，CXCR3L 为 0.374–0.835。额外按已知 MMR 分层并调整 ISG、T 细胞 IFNG、MHC-I、免疫表达与纯度后两者均衰减。秩转换及去标记重训的区间或 q 也提示不确定。扩展集是此前用过的 13 个单位，患者身份未全部核实，虽方向相同但区间宽，不能算独立确证。</p>
<h3>分组只用于展示</h3><p>以各来源中位数为界，等于中位数计入低组。Tex 高的 35 人中 22 人双高，仅 6 人偏辅助、5 人偏调节，另有 2 人两个伙伴都不高。保留这两人，避免强行分组。数值为来源内中心化后的标准化均值，单高组不足以支撑独立比较。</p>'''
s+=tbl(read('data_groups')[['group','n','MHCII','CXCR3L','ISG','B_GC_RGS13','Mye_mregDC_LAMP3']])
s+='''<h2>2　公开数据已回答和仍缺少的问题</h2>
<p><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE303070">GSE303070 CosMx</a> 使用肿瘤区原始顶层注释。逐视野识别 CXCL13 与 FOXP3 恰有一个检出的 CD4 细胞，比较两组周围上皮 MHC-II 或 CD8 耗竭标记（PDCD1、LAG3、HAVCR2）的总计数，每千个目标谱系转录本标准化。取最近 20 个细胞和第 81–100 个邻居，表达比较要求两环均可估计；先求同视野组差，再对视野等权、患者等权。近远按邻居位次定义，不能换算成固定微米。双阳、双阴均未进入。不能把上皮直接等同恶性，也没有控制每个病理亚区。</p>'''
s+=tbl(e.query("endpoint=='expression' and minFOV==1")[['compartment','scale','donors','positive','median','p','q']])
s+='''<p>上皮近减远 6/10 为正，q=1。CD8 近减远 5/6 为正，名义 P≈0.043，24 项 BH 后 q≈0.620。小样本及零差值令渐近 P 不稳定，不能作为阳性证据。near、far 与 diff 各自取患者中位数。</p>
<h3>为什么不能直接按标称病例数下单？</h3>'''
s+=tbl(read('yield'))
s+='''<p>此表只要求近邻可测，因此 CD8 从 6 增到 9。若要求每个视野两类 CD4 各至少 5 个可测中心，两个终点分别只剩 4 人。不能将该比例直接移植至全切片平台，也不能因为稀有而只挑热点。</p>
<p><a href="https://doi.org/10.6019/S-BIAD2208">S-BIAD2208</a> 公开元数据列出 15 位 Xenium 患者。逐一检查 19 个区域的特征表，均含 CD4、CXCL13、FOXP3、CD8A、LAG3、PDCD1、TCF7、CXCL9/10、CD74，均缺 HLA-DRA、HLA-DRB1、IL21、BCL6。可继续检验伙伴分布与趋化环境，尚未分析完整表达矩阵。CD74 不能单独证明肿瘤上皮 HLA-DR 蛋白阳性。此次检索不排除另有合适数据。</p>
<h2>3　文献已覆盖什么，论文还可增加什么？</h2>
<ul><li><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC8772395/">Pelka 等</a> 已做恶性 ISG/MHC-II 与邻近 CXCL13 的空间分区；主队列也含该来源。仅重复两种信号相关不能建立新颖性。</li>
<li><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC13350345/">CRC IL21 与 CXCL13⁺ CD4 研究</a> 已使用多重荧光。新增价值是同一患者、同一组织和相同 CD4 分母下，直接比较两个伙伴并辨别上皮与免疫 HLA-DR。</li>
<li><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC10411481/">CRC 类器官研究</a> 支持 IFN 对上皮 MHC-II 的影响。阳性空间结果仍不能确定因果方向。<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC11294822/">SPP1 与坏死相关工作</a> 已有明确先例，暂不将 SPP1 加进首轮核心面板。</li></ul>
<h2 id="pilot">4　组织验证的预设方案（建议，尚未注册）</h2>
<p><b>先决条件</b>　确认组织来源、合规授权、去标识化和研究发表权限。优先独立、未接受新辅助治疗的原发 CRC 手术全切片，按病例连续入组，记录 MMR、部位、分期、坏死、肿瘤中心与边缘。仅按技术质量预筛，不按 CXCL13 高低挑选。首轮 8 人尽量覆盖两类 MMR，只评估技术，不估计或筛选疗效。</p>
<p><b>最低配置</b>　DAPI、pan-CK、HLA-DR、CD45、CD3、CD4、CXCL13、FOXP3。病理界定肿瘤区域内，以 pan-CK⁺CD45⁻ 细胞为上皮分母，排除与免疫细胞分割冲突的对象；连续膜强度作为补充。CXCL13 优先用能可靠归属细胞的原位 RNA，若为蛋白先验证胞外沉积和归属误差。处理批次对 MMR 均衡，结果判读盲法。<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC7239569/">SITC 多重染色验证共识</a>供质控参考。</p>
<p><b>一个主要终点</b>　患者级上皮 HLA-DR 阳性比例与 log[(A+0.5)/(B+0.5)] 的关联。A 为 CD3⁺CD4⁺CXCL13⁺FOXP3⁻ 数，B 为 CD3⁺CD4⁺FOXP3⁺CXCL13⁻ 数。按患者汇总全片肿瘤区域，不将视野充当独立重复。预设 MMR、肿瘤部位与批次，分别报告未调整及调整结果与区间。双阳、双阴单列，稀疏时补做计数模型与伪计数敏感性。仅表述标记表型，不能认定 Tph、Tfh 或 Treg 的功能。该端点与单细胞概率模型是正交复核，不是相同估计量。</p>
<p><b>可选升级</b>　若论文要验证给定 Tex 后的差异，同片增加 CD8、PD-1 和 CD39 或 LAG3，另报加入 CD8 耗竭样比例后的模型。没有这些标志物的核心版不可称为双分支完整验证。次要空间终点在同病理区域和相近免疫密度内，对照标记置换与预设近远环。用独立患者作统计单位。CD20、CD68 用于识别 B 聚集及髓系误归属，单凭 CD20 不定义成熟 TLS。</p>
<p><b>试点放行</b>　建议先用 2 例评估染色与分割，再完成余下 6 例。暂定至少 6/8 例通过病理审核，每例有 ≥500 个可判肿瘤上皮、≥100 个 CD4 T、A 和 B 各 ≥10 个，跨批桥接与单标/多标结果可接受，且能取得可重算的坐标和原始图像。阈值是拟议的技术可行性指标，不是文献标准；正式队列不按 A 或 B 阳性数排除生物学低值。若不达标，先区分技术漏检和真实稀少，改标记或缩减目标。严禁按试点 P 值决定扩样。试点完成后锁定盲法及分析方案，扩样另行决策。</p>
<h2 id="cost">5　先估可行性，再比较报价</h2>
<p>按双侧 α=0.05、80% 把握度、3 个协变量自由度、Fisher z 偏相关近似。假定 20% 技术损耗。效应大小是假设，不取自当前显著结果。正式方案须按试点的有效率、稀疏性、批次与实际模型重新模拟。</p>'''
r=[]
for effect in [.25,.30,.35,.40,.45]:
 n=int(np.ceil(((norm.ppf(.975)+norm.ppf(.8))/np.arctanh(effect))**2+6))
 r.append([effect,n,int(np.ceil(n/.8))])
s+=tbl(pd.DataFrame(r,columns=['目标偏相关','独立可评估例数','预计需筛查例数']))
s+='''<aside>试点报价计算器 · 所有输入使用同一币种，留空表示尚未报价<br>
<label>开发与固定费 <input id="f" type="number" min="0"></label>
<label>每例组织与病理 <input id="b" type="number" min="0"></label>
<label>每例成像与分析 <input id="a" type="number" min="0"></label>
<label>其他费用含税差 <input id="e" type="number" min="0"></label>
<label>例数 <input id="n" type="number" min="1" value="8"></label>
<p id="result">等待填写报价</p></aside>
<script>const fields=Array.from(document.querySelectorAll('input'));function update(){let [f,b,a,e,n]=fields.map(x=>Number(x.value));document.getElementById('result').textContent=fields.some(x=>!x.value||!x.validity.valid)?'请填完所有项目，无费用填 0':'预计合计 '+(f+(b+a)*n+e).toLocaleString()+'，每入组例 '+((f+(b+a)*n+e)/n).toFixed(2)}fields.forEach(x=>x.oninput=update)</script>
<p>可询价入口　<a href="https://www.wehi.edu.au/facilities/advanced-histotechnology-facility/">WEHI Advanced Histotechnology Facility</a>（外部合作、原位杂交、多重染色）及<a href="https://www.panovue.cn/service">佰诺全景</a>（多标荧光与全幅扫描）。均未确认可接受本面板或提供病例，报价、交期与同片兼容性待核实。优先样本所在地的平台。<a href="RFQ.html">中英文询价草案</a>。</p><h2>结果索引</h2>'''
s+=' · '.join(f'<a href="{p.name}">{p.stem}</a>' for p in sorted(Path('.').glob('*.tsv')))
Path('index.html').write_text(s+'</html>')
print(r)
