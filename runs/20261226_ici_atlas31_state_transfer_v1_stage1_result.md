# 20261226 atlas31 → ICI 细状态迁移 v1 · Stage 1 结果

> 预登记：[ICI_ATLAS31_STATE_TRANSFER_TRIAD_PREREG_20261226.md](../docs/ICI_ATLAS31_STATE_TRANSFER_TRIAD_PREREG_20261226.md)（含修订 A1、A2）
> Stage 0 记录与「ICI 是否已有 Tex/Tph」的更正：[本运行的第一份记录](20261226_ici_atlas31_state_transfer_v1.md)
> 读过的卡片：gene-space、annotation、stats、server
> 结论先说：**按预登记的验收门，三谱系的全部目标状态都不可迁移，Stage 2 的离散标签丰度复现就此停住。**

## 1. 一句话结论

把 atlas31 的 L4 细状态迁移到 ICI 图谱，`CD8T_TexLike_*`、`CD4T_TfhTphLike_*`、`MonoMac_MacLike_CXCL9` **七个目标状态全部没有通过第 1 道门**（LOSO argmax 召回 ≥ 0.70）。把它们合并成粗家族也没过。因此预登记第 4 节的三谱系丰度复现**不执行**——不是结果为阴性，而是这条读数通道按自己的规则就不成立。

## 2. 第 1 道门：atlas31 自身的留一来源召回

留一来源（LOSO）在 **atlas31 内部**做，与 ICI 图谱无关：每次留出 1 个来源，用其余来源训练，看留出来源的细胞能否被判回原状态。每状态上限 2000 细胞，种子 20261226，特征 15,252 个（`withISG` 主版本）。

| 目标状态 | 留出细胞 | LOSO 召回 | 过门 |
|---|---:|---:|---|
| `CD4T_TfhTphLike_CXCL13` | 2000 | 0.6645 | 否 |
| `MonoMac_MacLike_CXCL9` | 2000 | 0.6640 | 否 |
| `CD8T_TexLike_XCL1` | 2000 | 0.6165 | 否 |
| `CD4T_TfhTphLike_IFNG` | 2000 | 0.5500 | 否 |
| `CD8T_TexLike_LAYN` | 2000 | 0.5035 | 否 |
| `CD8T_TexLike_HAVCR2` | 2000 | 0.4605 | 否 |
| `CD8T_TexLike_ENTPD1` | 2000 | 0.3620 | 否 |

全谱系过门情况：Endothelial 7/13、Stromal 11/20、BPlasma 6/17、Myeloid 15/39、**TNK 6/47**。

## 3. 合并成粗家族也不行（描述性，post hoc，不改门）

看过上表之后才做的检查，按 G-11 标注为 **post hoc**，只作描述，不作为放宽规则的依据：把同家族的细分合并后重算召回。

| 合并家族 | 细胞 | 合并后召回 |
|---|---:|---:|
| `CD8_Tex`（HAVCR2 / LAYN / ENTPD1 / XCL1） | 8000 | 0.6700 |
| `CD4_Tph·Tfh`（CXCL13 / IFNG） | 4000 | 0.6905 |
| `Mac_CXCL9·ISG` | 2000 | 0.6640 |

**都仍低于 0.70。** 所以这不是「细分切得太细」那么简单：误判是发散的，`CD8T_TexLike_ENTPD1` 的错误流向 `CD8T_Unresolved_CD84`（0.085）、`CD8T_TemLike_PTGDR`（0.062）等家族外状态，而不只是在 Tex 内部互串。既然合并版本也过不了门，就没有「改粗一点再试」的余地。

## 4. 这不是方法的问题：同一流程能到 0.99

同一套特征、同一个分类器、同一套 LOSO 流程，在真正离散的细胞类型上召回很高：

| 状态 | LOSO 召回 |
|---|---:|
| `DC_pDC_LILRA4` | 0.9940 |
| `DC_cDC1_CLEC9A` | 0.9565 |
| `DC_LCLike_CD207` | 0.9150 |
| `DC_ASDCLike_SIGLEC6` | 0.9026 |
| `Gran_Neutrophil_S100A12` | 0.9005 |

T/NK 内部的高低分布也自洽：**排前面的几乎全是瞬时程序**——`CD4T_Cycling_MKI67` 0.784、`CD8T_Cycling_TOP2A` 0.755、`CD4T_TregLike_IFIT1` 0.743、`NKILC_Cycling_MKI67` 0.739；**垫底的全是分化连续谱上的状态**——`CD8T_TexLike_ENTPD1` 0.362、`CD8T_TemLike_GZMK` 0.3195、`CD4T_MemoryLike_GZMK` 0.3135、`CD8T_TnTcm_CCR7` 0.3085。

可迁移的是离散细胞类型与瞬时程序；不可迁移的是 T 细胞分化与耗竭的连续谱。

## 5. 与 ICI 侧此前的独立测量一致

ICI 图谱自己量过同一件事，结论方向相同：离散 `CD8_Tex` 跨嵌入召回 0.525、`CD8_Tex_GZMK` 0.441，这正是 2026-12-13 写[连续评分规格](../docs/ICI_ATLAS_V2_TEX_CONTINUOUS_SPEC_20261213.md)的理由。现在从 atlas31 这一侧、跨 66 个来源、用完全不同的流程量，得到 0.36–0.50。

**两个图谱、两套方法、两个方向，指向同一件事：这些耗竭与滤泡辅助状态，作为离散标签不能跨来源、跨嵌入稳定传递。** 这比任何一侧单独的数字都更可靠。

## 6. 这对 Tex–Tph–CXCL9 三谱系意味着什么

- 三谱系**在离散标签层面无法在 ICI 图谱上复现**，而且原因可以量化，不是数据量不够：每状态 2000 细胞、52–59 个来源，仍只有 0.36–0.66。
- 这并不否定三谱系本身。它否定的是「用离散细状态的丰度来检验它」这条路。
- 仍然成立的路是连续程序，也就是 ICI 侧 2026-12-13 已经改用的那条。它不需要离散迁移，本运行的结论不影响它。
- 顺带说明了一件事：ICI 逐细胞表里的 `tnk_state_node` 之所以需要按 `_reclaimed` 分开报告（见 [G-50](../guardrails/annotation.md)），背后是同一个现象——那条连续谱上本来就没有稳定的离散边界，硬阈值划出来的边界换一批来源就会移动。

## 7. 第 2–5 道门与迁移覆盖率

五个谱系的 ICI 细胞全部预测完毕（`withISG` 主版本）。按冻结的拒识规则，概率或 margin 低于本状态 LOSO 校准分位、或本状态未过第 1 道门的细胞，一律记 `unassigned`：

| 谱系 | ICI 细胞 | 未分配 | 分到的状态 | 过全部五道门 |
|---|---:|---:|---:|---:|
| TNK | 3,079,360 | **96.26%** | 6 | 1 |
| Myeloid | 509,767 | 85.03% | 15 | 15 |
| BPlasma | 460,884 | 88.66% | 6 | 5 |
| Stromal | 131,479 | 65.00% | 11 | 5 |
| Endothelial | 57,968 | 73.60% | 7 | 5 |

atlas31 的 136 个参考状态里，只有 45 个在 ICI 上分到过细胞，31 个通过全部五道门，**目标状态一个都没有**（它们在第 1 道门就被拒识，从不进入分配集合）。

T/NK 尤其彻底：308 万细胞里只有 3.74% 得到分派，分到的 6 个状态里 4 个是周期或 ISG 状态，唯一全门通过的是 `NKILC_Cycling_MKI67`。这正是第 4 节那个格局的直接后果——**能迁移的全是瞬时程序，而三谱系要的是连续谱上的位置。**

两点要说明，都不影响结论：

- `NKILC_ILC3Like_KIT` 的身份一致率算出 1.0，是因为 ICI 的身份层根本没有 `ILC` 这个节点（只有 `CD8_ab`、`CD4_conv`、`CD4_Treg`、`NK_CD56dim`、`NK_CD56bright`、`MAIT`）。这是「无法评估」，不是「不一致」。
- `CD4T_TregLike_IFIT1` 以 0.1021 的身份不一致率、差 0.0021 没过第 2 道门。按 G-11 不调阈值。

与 ICI 自带 `tnk_state_node` 的一致率（只报告，不作判据，预登记修订 A2）：迁移所得的 `CD4T_TregLike_IFIT1` 有 94.7% 落在 ICI 的 `CD4_Treg`；`CD8T_Cycling_TOP2A` 有 95.5%、`CD4T_Cycling_MKI67` 有 68.8% 落在 `T_ambiguous_identity`，也就是 ICI 刻意安置增殖细胞的地方。迁移在它能工作的地方是自洽的，这反过来支持上面的判断：失败的是特定的一类状态，不是整条流程。

## 8. 没有做的事

- Stage 2 的三谱系丰度复现：**按规则停住，不执行**。
- `noISG` 敏感性版本：主版本已在第 1 道门停住，再跑一个敏感性版本不会改变结论，未跑。
- 不放宽任何门，不改目标状态的粒度，不换分类器重试。按 G-11，看过结果之后只修代码错误。

## 9. 产物

运行目录 `${PANCANCER_ROOT}/Project_v5/runs/20261226_ici_atlas31_state_transfer_v1/`：

- `results/features/`：`features_withISG.txt`（15,252）、`features_noISG.txt`（15,194）、`panel_index.tsv`
- `results/train_withISG/<谱系>/`：参考训练矩阵、`obs.tsv.gz`、`measured.npz`
- `results/model_withISG/<谱系>/`：`model.pkl`、`loso_cells.tsv.gz`、`calibration.tsv`
- `results/transfer_withISG/`：逐细胞迁移标签与概率（私有，不出仓库）
- `results/cellstats/`：逐细胞 panel 深度、检出基因、23 个 marker 的检出
- `results/gates/`：`gates.tsv`、`concordance_tnk_state_node.json`

## 10. 代码错误与修正（均在冻结后，只改错不改规则）

1. `01_train_matrix.py` 的 receipt 把 Endothelial 的状态数报成 159：`l4_name` 是 Categorical，`value_counts()` 返回全部类别。改为先 `astype(str)`。
2. celltypist 在 `classifier.py` 里对输入就地裁剪（`indata[indata > 10] = 10`），COO 矩阵不支持就地赋值。改为只把留出的预测块转稠密。
3. `03_predict_ici.py` 原先从 `cell_id` 推 counts 分片目录名，对 `legacy_authority` 那几个来源不成立；改为先读全部 24 个分片的细胞清单建索引，两种键形式都试。
4. 第 2 道门的身份映射写错了两处，都在看到结果后修正，只改代码不改规则：其一，把 ICI 刻意不给身份的 `T_ambiguous_identity` 细胞算成了「不一致」，应当移出分母——ICI 的身份重建本就把增殖与无法判定的 T 细胞统一放在那里；其二，`identity_node` 的取值带谱系前缀（`TNK_CD8_ab` 而非 `CD8_ab`），导致期望集合一个都匹配不上，一致率全部算成 0。两处修正后目标状态仍然一个都没有进入分配集合，第 1 节的结论不受影响。
