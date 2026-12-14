from pathlib import Path
import pandas as pd
def rd(k):return pd.read_table(k+'.tsv')
def table(d):return '<div>'+d.to_html(index=False,border=0,float_format=lambda x:f'{x:.4g}')+'</div>'
def ref(url,name):return f'<a href="{url}">{name}</a>'
def pm(k,name):return ref('https://pmc.ncbi.nlm.nih.gov/articles/PMC'+str(k)+'/',name)
def geo(k):return ref('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE'+str(k),'GSE'+str(k))
s="""<!doctype html><html lang="zh"><meta charset=utf-8><meta name="viewport" content="width=device-width,initial-scale=1"><title>T4.15｜CRC 伙伴关联与文献方法对照</title><style>body{max-width:990px;margin:40px auto;padding:0 18px;font:16px/1.75 system-ui;color:#18344a}h2,a{color:#007269}h2{margin-top:40px}td,th{padding:7px 9px;text-align:right;border-bottom:1px solid #d8e2ea}table{border-collapse:collapse;font-size:14px}div{overflow:auto}svg{vertical-align:middle}strong{color:#9f4413}aside{background:#eaf5f3;padding:16px}article td,article th{text-align:left;vertical-align:top}article td:first-child{min-width:145px}summary{cursor:pointer;color:#007269} @media print{h2,h3{break-after:avoid}tr{break-inside:avoid}}</style>
T4.15　/　2026.12.13　/　内部研究报告
<h1>CRC 中 Tex 与两个 CD4 伙伴的关联</h1>
<aside>两条 Tex 关联在控制另一伙伴后均保留。Tph 和 Treg 在本队列有正向边际相关，控制 Tex 后接近零。恶性 MHC-II 更偏向 Tph 的现象可作为探索性结果。现有数据不足以证明分支调控、抗原特异、细胞接触或临床预测。</aside>
<p><a href="#stats">统计复盘</a>　<a href="#studies">原始研究</a>　<a href="#plan">下一步</a>　<a href="#tables">复核表</a></p>
<h2>1　同一批患者，边际关联和条件关联回答不同问题</h2>
<p>入组沿用 T4.13 的 72 人、4 来源。各来源内部中心化后合并 Pearson 相关，按来源重抽患者 10,000 次，每次重新中心化。下图横线为 95% 百分位区间。去标记重训从原分类特征中剔除细分面板的所有重叠基因，再用原参考集重新训练，非新增独立患者。</p>"""
t=rd('intervals')
s+='<div><table><tr><th>条件关联</th><th>分类</th><th>−1　　　　　0　　　　　1</th><th>r</th><th>95% 区间</th></tr>'
for key,label in [('Tex_Tph','Tex–Tph | Treg'),('Tex_Treg','Tex–Treg | Tph'),('Tph_Treg','Tph–Treg | Tex'),('II_Tph','MHC-II–Tph | Tex'),('II_Treg','MHC-II–Treg | Tex')]:
 for x in t[(t.cohort=='CRC')&(t.metric==key)].itertuples():
    color,name=('#00786b','原模型') if x.model=='data' else ('#b35824','去标记重训')
    s+=f'<tr><td>{label}</td><td>{name}</td><td><svg width="300" height="24"><path d="M150 0V24" stroke="#888"/><path d="M{150+x.low*145} 12H{150+x.high*145}" stroke="{color}" stroke-width="3"/><circle cx="{150+x.estimate*145}" cy="12" r="5" fill="{color}"/></svg></td><td>{x.estimate:.3f}</td><td>{x.low:.3f} ~ {x.high:.3f}</td></tr>'
s+='''</table></div><p>原模型三条边际相关为 0.641、0.544、0.335。Tph–Treg 控制 Tex 后 r=−0.021，区间仍允许约 ±0.23 的相关。不能声称严格独立。Tex 可能是共同环境的读数，也可能受两伙伴共同影响，条件化本身可引入偏差。该分析仅描述线性结构。</p>
<p>控制来源及 Tex 后，MHC-II 与 Tph、Treg 的偏相关相差 0.579 [0.206, 0.929]，去标记重训为 0.508 [0.119, 0.871]。不同调整集合不能互换。T4.13 额外控制可得 MMR、ISG、IFNG、MHC-I、纯度和组成等后差值 0.261 [−0.230, 0.708]，交互 β=0.201 [−0.463, 0.864]。T4.14 加入 MHC-II 后留源相对误差合计上升 42.1%。完整模型的衰减与共同炎症背景相容，也可能来自共线性、调整中间变量及样本量限制。</p>'''
s+=f'''<p>{geo(205506)} 为新辅助治疗研究。按 GEO 样本标题核查入组 13 条肿瘤记录对应 13 位患者，7 份治疗后、6 份未治疗。排除全队列后 59 人中，两条 Tex 偏相关为 0.531、0.462。{geo(178341)} 与 Pelka 研究重叠，不能把本次 CRC 发现称为对该论文完全独立的验证。</p>
<h2>2　细分状态提供了什么信息？</h2>
<p>保留连续分类概率。每个细胞的父类概率乘以面板任一基因检出指示，再除以父类概率总和。对应表中 within。joint 以整个 CD4 或 CD8 为分母，two 要求至少两个基因检出。各面板非互斥。parent 为 CD4 时用所有 CD4。下表是去标记重训后的探索结果。分类器参考留出 AUC 为 Tph 0.869–0.937、Treg 0.973–0.976、Tex 0.900–0.931，未直接验证细分状态准确率。</p>'''
s+=table(rd('panel')[['proxy','parent','genes']])
s+=table(rd('refit_edges').query("cohort=='CRC' and family=='within'")[['x','y','r','p','q']])
s+='''<p>终末样与反应相关标记都和两个伙伴同向；前体样指标更弱，部分方向为负。终末样相关差为 0.097 [−0.093, 0.316]，反应相关差为 0.110 [−0.109, 0.350]，不能把某一阶段专属分配给一个伙伴。Treg 活化与滞留标记均与 Tex 正向。滞留相关标记不证明组织驻留，反应相关标记不证明识别肿瘤。</p>
<p>直接在全部 CD4 内计算检出比例，避免拿不同分母硬比。恶性 MHC-II 与 CXCL13 检出 r=0.604，与 CXCR5 检出 r=−0.074。辅助样三基因与滤泡样三基因的相关差 0.414 [0.246, 0.598]。控制 CD4 平均检出基因数后差 0.548，但扩展集同口径为 −0.796 [−1.180, 0.308]。单细胞未检出 CXCR5 不代表蛋白阴性，不能据此认定 Tph 或排除 Tfh。intervals 中 helper_vs_follicular 使用不同分母，优先采用 same.tsv 的直接比较。</p>'''
s+=f'''<h3>扩展来源不能按新增独立验证计数</h3>
<p>{geo(161277)} 3 个、{geo(188711)} 5 个、{geo(200997)} 5 个合格单位，前两组可由公开标题回查，最后一组尚未逐例核实患者键。来源编号与主数据无交集，但 T4.9 已看过，且扩展筛选未要求巨噬细胞数。13 个单位的 Tex–Tph、Tex–Treg 边际 r=0.436、0.689，组内 q=0.429、0.109。控制另一伙伴后 r=0.784、0.866，Tph–Treg 控制 Tex 后降到 −0.735。小组内中心化、部分相关放大和不稳定区间限制解释。仅保留标题可追踪的 8 个单位时，MHC-II–Tph 边际 r=0.104。尚无独立确证。</p>'''
s+='''<h2 id="stats">3　统计审计｜哪些要求超出了发现问题？</h2>
<article><table><tr><th>检验</th><th>保留它回答的问题</th><th>容易产生的误判</th></tr>
<tr><td>患者聚合、来源内置换</td><td>同一来源内患者是否共变，避免把细胞或点位当独立供者。</td><td>不宜放松。来源内中心化仍可能由某一来源贡献较多变异，需展示各来源及区间。</td></tr>
<tr><td>maxT、训练 4/5、留出 5/5</td><td>控制大批候选边的家族错误，筛出高度一致的泛癌边。</td><td>比常规网络发现更苛刻。一个小组方向变化就能淘汰异质性真实边。5 折训练集重叠，也不等于 5 次独立重复。</td></tr>
<tr><td>三条边同时为正</td><td>预定缺氧、CAF、SPP1、ESM1 中心结构是否全部存在。</td><td>全局零假设与合取检验不同。CRC 整体 P=0.0085，最弱边 P=0.152，合取 q=0.304。前者不能代替后者，后者也不能否定单边。</td></tr>
<tr><td>删 PC1、加入 IFN 及全部组成</td><td>共有转录变化之外还剩多少条件关联。</td><td>真实炎症生态可能随共同成分一并被去掉。保留总关联和调整后结果，不把衰减解读成已证明混杂。</td></tr>
<tr><td>所有敏感性模型合并 BH</td><td>探索大量变体时避免挑选最小 P。原 T4.13 的 81 项和 114 项检验含重复问题。</td><td>对少量明确主问题可能保守。T4.15 按分析族呈现，绝不能因 q 更小声称升级验证。新队列事前锁定主检验，全部历史结果照报。</td></tr>
<tr><td>来源留出误差、交互及近减远</td><td>预测迁移、效应修饰、局部空间特异性分别成立吗？</td><td>是不同的更强命题，不是发表患者共变的三个必经门槛。阴性结果限制相应措辞。</td></tr></table></article>
<p>反方向也有不足。反复看过同一批样本、调整标记和筛选口径，分组 BH 无法消除研究路径选择偏差。多次使用同一队列或相近签名不能替代独立数据、组织定位或功能验证。当前所有新增比较均为探索。</p>
<h2 id="studies">4　原始文献如何从共变继续推进</h2><p>针对代表性原始研究的定向方法对照，非系统综述或文献频率统计。各篇的分析单位、技术和问题不同，不用某一篇的阈值替代自己的方案。</p>'''
lit=[
(ref('https://www.nature.com/articles/s41586-025-09053-4','CoVarNet · Nature'),'细胞频率 Pearson 相关、FDR 与特异性筛边，用 nsNMF 提名节点，再用 10,000 次节点标签置换评估网络连接度。','空间切片检验相对共定位。支持超出背景的模块组织，不要求预先指定的四个节点全部被找回。'),
(pm(8526411,'EcoTyper · Cell'),'跨肿瘤状态共现用 Jaccard 重叠组织生态型。','映射至其他数据与组织，评估临床关联。生态类别可重复不意味着任意两细胞相互驱动。'),
(pm(8772395,'Pelka 等 · CRC'),'分 MMR 背景，在患者层面对各程序五个分位数计算 Pearson 相关，汇总 Fisher 变换，用 10,000 次患者标签置换及 BH FDR 10% 筛边。','对高 CXCL13 病例做 GeoMx 分区及成像。支持恶性 ISG/MHC-II 与免疫 CXCL13 局部伴随；所选病例无法估计普遍性。'),
(pm(8976074,'Qi 等 · CRC'),'14 个 CRC 队列比较细胞浸润，正相关判据为 Spearman ρ>0.3、FDR<0.05。','免疫荧光、空间转录组、通路和预后。FAP⁺ 与 SPP1⁺ 的近邻证据不能直接替换为 CXCL8 CAF 和四谱系机制。'),
(pm(11294822,'巨噬细胞空间生态 · Cancer Discovery'),'用单细胞与多重成像区分巨噬状态并比较病理区域、邻域。','SPP1 与坏死缺氧已有先例。新价值应放在病理区内状态变化及跨患者重复。'),
(ref('https://www.nature.com/articles/s41590-024-01792-2','肺癌免疫聚集区 · Nature Immunology'),'治疗前肺癌中以趋化因子及免疫细胞定位定义区域，细分 TCF7 相关结构。','多重空间测量与疗效关联。肺癌空间亚型可启发 CRC，不能作为其独立验证。'),
(pm(6673650,'耗竭异质性研究'),'区分祖细胞样与终末耗竭状态，结合模型内功能和治疗反应。','细胞发育命题需要额外证据。单次横截面不能推出前体到终末的转换。'),
(ref('https://pubmed.ncbi.nlm.nih.gov/36792124/','CRC CD39/CD103'),'11 例 MMR 完整型 CRC 联合外显子、RNA 与免疫细胞表型。','用新抗原反应检测支持特异识别。我们的任一标记检出不能替代双阳性，更不能替代功能检测。'),
(pm(10411481,'CRC 类器官 MHC-II'),'15 个原代肿瘤类器官比较 IFNγ 应答及 MHC-II 诱导差异。','支持 IFN 影响恶性 MHC-II 的可行性，不能证明 MHC-II 选择性招募 Tph。'),
(ref('https://pubmed.ncbi.nlm.nih.gov/42427706/','CRC 肿瘤内源 MHC-II'),'在不同背景的结肠癌小鼠模型中检验肿瘤细胞 MHC-II 的必要性。','机制证据有特定模型边界，不能直接迁移为人体患者的 Tph/Treg 分支机制。')]
s+='<article><table><tr><th>原始研究</th><th>起点与统计</th><th>下一步及结论上限</th></tr>'+''.join('<tr>'+''.join('<td>'+x+'</td>' for x in row)+'</tr>' for row in lit)+'</table></article>'
s+='''<h2 id="plan">5　建议如何写稿和安排独立验证</h2>
<ol><li>主图先展示两条 Tex 边、伙伴间边际相关和条件相关。逐来源画点和区间，避免以未显著证明独立。主文句子可写为 “在 CRC 患者间，Tex 与两个 CD4 伙伴分别保持正向关联；在给定 Tex 后，两伙伴间未观察到清晰的剩余线性关联。”</li>
<li>第二图展示恶性 MHC-II 和 CXCL13⁺ CD4 表达。区分细胞表达、Tph 分类概率、Tfh 样标记及抗原特异性。与 Pelka 对比的增量在于同一患者内两个伙伴的直接比较，不能声称首次发现 MHC-II–CXCL13。</li>
<li>独立队列事前固定患者键、治疗时点、标签和参考模型。将两条 Tex 关联作为同一主检验族，分别报告效应与区间；若主张两条均存在，另报合取。伙伴差以配对重采样直接比较。MHC-II、IFN 和交互各自回答另一个问题。现有扩展组只用于估计不确定性。</li>
<li>空间定位优先区分肿瘤上皮与专业 APC，区分 CXCL13⁺ CD4、FOXP3⁺ CD4 和 CD8。以患者为重复，在同一病理区、相近局部细胞密度下对照近远及随机标记。SPP1 单独对照坏死与非坏死区。直接作用、发育轨迹和临床预测需要各自的额外验证。</li></ol>
<h2 id="tables">复核表与统计范围</h2><p>基础关联每个队列 6 项，joint、within、two 各 14 项，分别用 9,999 次来源内置换和 BH。条件偏相关以来源内残差置换并重新投影，30 项一起 BH。区间为非同时覆盖的来源分层百分位区间，未重训每一个重抽样模型。小队列区间仅供描述。same 表用 5,000 次重抽；contrast 表用 3,000 次；intervals 表用 10,000 次。面板覆盖总数包含原 T 数据中的两个癌种，不能当作 CRC 患者数。</p>'''
s+=' · '.join(ref(p.name,p.stem) for p in sorted(Path('.').glob('*.tsv')))
Path('index.html').write_text(s+'</html>')
