# 2026-12-26 Atlas31 状态迁移到 ICI 图谱：Stage 0 零效应对账

[预登记](../docs/ICI_ATLAS31_STATE_TRANSFER_TRIAD_PREREG_20261226.md)（冻结在先）· 留言板话题 `20261226_atlas31-to-ici-state-transfer`

本阶段只读、零效应，不产出任何迁移标签，不读任何三谱系关系。服务器运行目录尚未创建。已读规则卡：主清单、`gene-space`、`annotation`、`modules`、`stats`、`server`。

## 1. 为什么 ICI 图谱缺 Tex / Tph 离散态（已核对）

ICI L4 v1 的 T/NK 身份层由 `74a`/`74b` **去状态**重建：1,534 个身份特征明确剔除耗竭、ISG、应激与周期基因，换来 `Harmony` 召回从 0.4630 升到 0.7598。代价是 32 个 TNK 簇的 `identity_node` 只到 `CD8_ab`、`CD4_conv`、`CD4_Treg`、`NK_CD56dim/bright`、`MAIT`，`state_node` 只有 `Prolif`、`Stress_HSP`。Stage-6 细标签层确有 `CD8_Tex`（265,385）、`CD8_Tex_GZMK`（205,006）、`CD4_Tph_CXCL13`（178,833），但全部标为 `gradient_or_embedding_sensitive`，按该层自身的告诫不得单独承载定量结论。髓系一侧不同：`Mac_CXCL9_IFN` 作为离散簇保留在 L4 主分析内（c25 21,039 + c26 2,839）。

因此目前三谱系的两条 T 侧边只能用连续程序读，这不是遗漏，是上游为稳定性做的取舍。迁移要补的正是这一层。

## 2. 共同基因空间

| 集合 | 基因数 |
|---|---:|
| ICI 面板 v2 | 16,788 |
| atlas31 身份层 v1 | 36,382 |
| 两者交集 | **16,446** |
| atlas31 覆盖率 ≥95%（16,616）∩ ICI 面板 | **15,422** |

三谱系关键基因（`CXCL13`、`CXCL9/10/11`、`HAVCR2`、`LAYN`、`ENTPD1`、`TOX`、`PDCD1`、`TIGIT`、`IFNG`、`GBP1`、`STAT1`、`IDO1`、`CTLA4`、`TNFRSF9`、`ITGAE`、`MAF`）两侧 **0 缺失**。训练特征还要按 G-34 / G-35 再扣技术、应激、周期、性染色体与 ISG 基因，实际数目在 Stage 1 报告。

## 3. 来源重叠（影响独立性主张）

atlas31 有 66 个来源，ICI 图谱 v2 有 16 个，**重叠 3 个**：

| 来源 | 在 ICI 侧的身份 |
|---|---|
| `GSE294109` | **合格骨架**，pathological 家族，12 例 |
| `GSE256326` | 超进展队列，`ici_arm_admissible=False` |
| `GSE305078` | 无应答基线骨架，`ici_arm_admissible=False` |

主模型把这 3 个来源从参考集剔除；不剔除版只作敏感性。做外部独立性主张的其他运行需注意 `GSE294109` 这一条。

## 4. 参考侧目标状态的证据等级

| atlas31 状态 | 细胞 | 等级 | 来源数 | 最大来源占比 | 视图 |
|---|---:|---|---:|---:|---|
| `CD8T_TexLike_HAVCR2` | 35,798 | A | 63 | 0.210 | identity `CD8T_TexLike` |
| `CD8T_TexLike_LAYN` | 31,965 | B | 61 | 0.122 | identity `CD8T_TexLike` |
| `CD8T_TexLike_ENTPD1` | 39,880 | C | 63 | 0.109 | 仅 cluster |
| `CD4T_TfhTphLike_CXCL13` | 33,665 | C | 64 | 0.069 | 仅 cluster |
| `CD4T_TfhTphLike_IFNG` | 23,103 | C | 63 | 0.083 | state `CD4T_Cytotoxic` |
| `MonoMac_MacLike_CXCL9` | 11,341 | B | 64 | 0.101 | identity `MonoMac_MacLike` |

全部 `l4_main_analysis=1`，最大单一来源占比均远低于 G-18 的 0.5。但**两个 Tph 簇与 ENTPD1 Tex 簇都是 Grade C，且 Tph 在 atlas31 自己的三视图里不是 identity 节点**。也就是说参考侧对 Tph 的证据本身就比对 Tex 弱，迁移不会凭空改善这一点，Stage 1 的验收门与最终措辞都要照此设定。

## 5. ICI 侧单元规模（现有 607 单元缓存）

| 区室 | 单元 >0 | ≥20 细胞 | ≥50 细胞 | 非零中位 |
|---|---:|---:|---:|---:|
| `CD8_ab` | — | 573 | 551 | 677 |
| `CD4_conv` | — | 571 | 540 | 513 |
| `CD4_total` | — | 575 | 552 | 780 |
| `Myeloid` | 488 | 452 | 420 | 364 |
| `Mye_Mac_CXCL9_IFN` | 430 | **235** | **106** | **22** |
| `Mye_Mac_SPP1_TREM2` | 468 | 346 | 265 | 64 |

**CXCL9 髓系在单元层很稀疏**：每单元中位只有 22 个细胞，≥50 细胞的单元仅 106 个。丰度层的两条髓系边（E2、E3）会受此限制，Stage 2 要按 G-47 分开报告共同检出与双阳性单元的关系，并在功效不足时按预登记标 `underpowered_descriptive_only`，不靠放宽门槛凑样本。

## 6. 下一步

Stage 1 迁移尚未执行。需要先建运行目录与脚本，按预登记 §3 训练 per-lineage 参考、做 LOSO 拒识校准，并通过五道验收门后才进 Stage 2。
