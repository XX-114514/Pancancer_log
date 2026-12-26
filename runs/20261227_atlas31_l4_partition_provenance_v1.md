# L4 v1.4 的 159 簇分区出自哪里，以及由此撤回的一个结论

2026-12-27。承接 [CD8 耗竭簇拆分记录](20261226_ici_cd8_tex_substructure_v1.md)第 2、6 节标为未决的混杂。只做追溯与核对，没有新的运行。

## 1 结论

**循环论证成立，不是被排除。** 四个 TexLike 所在的 159 簇分区是用 **Harmony** 建的，与我上一轮用来「证明结构存在」的那个 Harmony 嵌入几乎同款构造。因此 **撤回**上一轮第 2 节「结构在数据里，是选解规则丢掉的」这一推断，以及它所依据的 ARI 0.436 对 0.069 的对比。

**我上一轮那个反证检验本身是无效的**：我论证「若是循环，scVI 也该在 Tex 上占优；实测它反而更差，故非循环」。但十个组**没有一个用 scVI** —— scVI 臂在 `embed3.py` 里写着，没有跑。标签既然不是用 scVI 建的，scVI 表现如何就不构成对循环的检验。这是推理错误，不是数据错误。

同时查清的一件事反而加强了上一轮的主结论：**`l4_name` 与 `cluster` 是一一对应的**。CD8T 的 21 个簇对 21 个 L4 名，四个 TexLike 就是簇 8、9、10、17。所以这四个「细分」是一次分区的簇身份，不是独立验证过的细胞状态；要求另一套流程「复现」它们，等于要求它复现那一次分区。

## 2 完整链条

```
atlas31_l3_mainstream_20261220   ← 159 簇分区在此生成
  embed3.py  Harmony on PCA, batch = source × chemistry,
             theta=2, nclust=50, random_state=31, max_iter_harmony=15
  per-group Leiden，各组分辨率不同
        ↓
atlas31_l3_v1_1_20261220         ← v1.1，summary.json 的 l3_cells = 2,375,295（与 master 行数一致）
        ↓
atlas31_l3_identity_v12
        ↓
atlas31_v13_20261221_1223/naming_v13.tsv
        ↓   159 行，method=transfer，basis 形如 v1.1=B_naive_NR4A3，逐行带 fraction / recall
atlas31_L4_v1.4  →  master_v14_private.pkl
```

各组的簇数与分辨率，合计正是 159：

| group | 簇数 | res | group | 簇数 | res |
|---|--:|--:|---|--:|--:|
| B | 14 | 0.8 | FibMural | 24 | 1.2 |
| CD4T | 21 | 1.2 | Gran | 7 | 0.4 |
| CD8T | 21 | 1.2 | MonoMac | 23 | 1.2 |
| DC | 14 | 0.8 | NKILC | 12 | 0.8 |
| EC | 16 | 0.8 | Plasma | 7 | 0.4 |

`14+21+21+14+16+24+7+23+12+7 = 159` ✓

**十个组全部走 Harmony 臂**：每个组目录下只有 `Harmony.npy` 与 `clusters_Harmony_res*.tsv`，没有 `scVI.npy`。

## 3 两套 Harmony 有多接近

| | L4 分区（`embed3.py`） | 上一轮的 hierarchy（`fit.py`） |
|---|---|---|
| 算法 | harmonypy on PCA | 同 |
| theta | 2 | 2 |
| random_state | 31 | 31 |
| max_iter_harmony | 15 | 15 |
| batch 键 | `source × chemistry` | `source` |
| nclust | 50 | `min(50, n_cells // 30)` |

只差 batch 键与 nclust。**这个距离不足以支撑「两个独立方法互相验证」的读法。**

## 4 因此撤回什么、保留什么

**撤回：**

- 「结构在数据里，是选解规则丢掉的」这一推断。
- 以 Harmony 的 ARI 0.436 对被选中解 0.069 作为该推断的证据。
- 上一轮第 2 节末尾那段「对循环论证的反证」，整段无效。

**保留（都不依赖 L4 标签，因而不受循环影响）：**

- 四个标志基因在细胞层面几乎互不相关（Spearman |ρ| ≤ 0.28），检出率 10–51%；三次运行**无一**达到 2 倍集中。这是基因层面的读数。
- 按预登记，atlas31 侧对照自身没过杠，两侧都不下结论。
- 分支层面 ICI 的耗竭集中度 3.00× 强于 atlas31 自己的 1.28×（面板读数）。
- 深度对照：ICI CD8 四个簇 UMI 中位数 3,632 / 4,430 / 3,056 / 2,735，耗竭簇不是最深的。
- **选解规则对未校正 PCA 的偏好本身仍然成立**，因为它用的全是无标签量：13 支里选未校正 PCA 的 5 支 dominance 在 0.042–0.083，选校正嵌入的 8 支在 0–0.024；TNK 与 Mac 被否掉的 Harmony 解 J 更高、`stable_fraction` 更高、dominance 为 0、簇数更多，仅因 `agreement` 低 0.025 与 0.072 落选。**但这只说明该规则偏向冗余嵌入家族，不再能说它「丢掉了 Tex 结构」**——后者要用独立于 Harmony 的证据，本轮没有。

**仍未决的：**

- `naming_v13.tsv` 记 CD8T 为 res 1.2 / 21 簇，而 `atlas31_l3_mainstream_20261220/CD8T/clusters_Harmony_res1.2.tsv` 只有 19 簇，差 2。`atlas31_l3_v1_1_20261220/merge_r1_into_main.py` 有一个 R1 合并步骤，可能解释这 2 个，但没有核实。不影响本轮结论。
- 要独立判断四个 TexLike 是否真有结构，需要一个与 Harmony 无关的证据源（例如蛋白、空间或外部队列），本轮没有做。

## 5 对 G-57 的修订

G-57（本记录推送时编号为 G-54，因与 `GUARDRAILS.md` 的同号规则冲突，已于 2026-12-27 改号）原文写「所用嵌入目前未查到」，现已查到，按本记录改写。
