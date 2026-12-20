# atlas31 L3：命名草案与不确定度（2026-12-20，待用户复核）

依据：[ADR-0006](../decisions/ADR-0006-atlas31-l3-mainstream-annotation.md)、[ADR-0007](../decisions/ADR-0007-atlas31-v2e1-l3-evidence-tier-v3-deferred.md)。上一步：[L3 启动记录](20261220_atlas31_v2e1_and_l3_start.md)。

## 结果概览
- 10 个亚谱系共 2,375,295 个非 QC 细胞，命名为 148 个 L3 标签，来自 165 个簇；同名簇已合并。
- 分辨率由人工选择，参照文献规模：

  | 分辨率 | 亚谱系 |
  |---|---|
  | 1.2 | CD4T、CD8T、MonoMac、FibMural |
  | 0.8 | NKILC、DC、B、EC |
  | 0.4 | Gran、Plasma |

- 每个簇的命名依据都写进了命名表的 basis 列，包括标记基因、对照文献和合并理由。表格：
  - [l3_naming_table.tsv](../inventories/analysis/2026-12-20/atlas31_l3_mainstream/l3_naming_table.tsv)，每个标签的证据和不确定度；
  - [names_*.tsv](../inventories/analysis/2026-12-20/atlas31_l3_mainstream/)，逐簇命名。
- 命名体系：
  - T 细胞：Zheng 2021 的 CD4/CD8 体系，加 Chu 2023 的 TSTR；
  - B 细胞：Ma 2024；
  - 巨噬：Nie 2026、Cheng 2021；
  - 成纤维：Luo 2022。
- 20 个标签（35,258 个细胞，1.5%）的名字里直接写明了问题：
  - `_singlesource`：最大单一来源占比 ≥0.5；
  - `Mix`、`doublet`：带其他谱系的基因；
  - `Unresolved`。

  这些标签按 ADR-0007 E1 保留，不删除。

| 亚谱系 | 标签数 | 细胞数 | 高置信比例 | 低置信比例 |
|---|---:|---:|---:|---:|
| CD4T | 18 | 495,063 | 0.62 | 0.16 |
| CD8T | 18 | 563,486 | 0.55 | 0.21 |
| NKILC | 12 | 121,603 | 0.70 | 0.12 |
| MonoMac | 21 | 434,655 | 0.60 | 0.19 |
| DC | 12 | 53,800 | 0.82 | 0.07 |
| Gran | 8 | 80,719 | 0.89 | 0.05 |
| B | 16 | 195,979 | 0.63 | 0.15 |
| Plasma | 6 | 118,568 | 0.73 | 0.10 |
| FibMural | 21 | 203,289 | 0.71 | 0.14 |
| EC | 16 | 108,133 | 0.70 | 0.13 |

## 逐细胞列（只在服务器，不作命名门槛）
- `l3_name`、`l3_cluster`。
- `nn_purity`：Harmony 空间 30 个近邻中同名细胞的比例。近邻参照集按来源均衡抽样，最多 30 万个细胞。
- `oos_prob`：按来源分组 5 折、多项逻辑回归给出的来源外概率。
- `l3_confidence`：两项都 ≥0.7 为 high；任一项 <0.4 为 low；其余为 medium。
- `l3_state`：
  - Cycling：Prolif 面板分数 ≥0.5，且组内稳健 z ≥3；
  - ISG：ISG / B_ISG / Mac_IFN 面板，判定方式同 Cycling；
  - Stress：只有 TNK 组有，Stress_HSP 面板分数 ≥2.5。
- `l3_exclusion_flag`：ADR-0007 E2。CD8T 组中 CD4/FOXP3 ≥2 个 UMI 且 CD8A/B 为 0 的细胞标 `CD4_in_CD8`；CD4T 组反过来标 `CD8_in_CD4`。
  - NK_in_T 没有计算，因为 L3 的标记矩阵里没有 CD3/TCR 基因。
- 同种型沿用 v2e 的 isotype 列。L3 的 HVG 排除了 IG 基因，所以 Plasma 簇没有按 IgG/IgA 分开，各簇 IgG 比例在 44–69% 之间。

## 运行中的修正（如实记录，均为代码层面，标签未变）
1. 状态列第一版用绝对阈值 0.5，结果 TNK 各簇有 40–98% 的细胞被标成 Stress，Fib/EC 有 20–50% 被标成 ISG。改为“面板分数 ≥0.5 且组内稳健 z ≥3”。
2. 改后 Stress 全部为 0：Stress_HSP 面板在 3 处截断，中位数又高，z 值到不了 3。Stress 改用绝对阈值 2.5。
   - 结果：TSTR 簇 48–75%、其余簇 16–30% 被标为 Stress。解离应激在 T 细胞中普遍存在，这一点如实保留。
3. 第一版的 NK_in_T 标记因为 CD3 基因缺失，退化成“NK 标记 ≥2”，误标了 30% 的 CD8 Temra。已删除这个标记。

## 待用户复核
1. 名称是否接受，尤其是这几类：
   - CD8 的四个 Tex 亚型：CXCL13_HSP、HAVCR2、LAYN、ZNF683；
   - Tem_GZMK 的三个亚型；
   - MonoMac 的 Macro_C1QC 与 Macro_C1QC_SPP1，以及 Macro_CD209；
   - FibMural 的 CAF_POSTN 与 CAF_COMP。
2. 分辨率要不要按亚谱系调整（每组都已算好 0.4–3.0 六档）。
3. 带 Mix / doublet / singlesource 的 20 个标签，下游是排除，还是保留并标注。
4. 复核通过后，生成逐细胞 L3 主表（v2e1 + L3 列），并在需要时补来源留出复现率。
