# TME v1 样本覆盖统计与来源检索 v4（2026-12-07）

- **取证时间：** 2026-12-07 约 20:30–22:40 UTC+8（12:30–14:40 UTC）。
- **性质：** 只读统计加公开数据库检索。服务器只读，没有重跑、修改或停止任何分析；没有下载任何数据。

## 用户要求

1. 找出去除了分选来源的泛癌图谱是哪一个。
2. 统计 `tme_v1.zarr` 的癌种分布，与同类泛癌文章比较数据量；下游计划尝试 MOFAcell 和 DIALOGUE。
3. 核查基质和内皮细胞很少的来源；确认 `integration_v2.zarr` 是否含恶性细胞；说明应补充什么样的数据。
4. 按缺口清单去 GEO 找候选数据集，并写入 `inventories/source_search/v4`。

## 检查过的内容

- 仓库：`STATUS.md`、`docs/MALIGNANCY_TME_V1.md`、`docs/ANALYSIS_READY_ZARR_V1.md`、`inventories/tme_v1/source_decisions_v1.tsv`、`inventories/tme_v1/scope_exclusions_v1.tsv`、`inventories/source_search/` 的 v1–v3、10/31 和 11/04 任务日志。
- 服务器（只读）：`integration_v2.zarr` 与 `tme_v1.zarr` 的 obs 列。
- 外部：GEO E-utilities（db=gds）和 GEO 系列/样本记录文本。

## 已观察事实

### 1. 两个对象

| 对象 | 细胞 | 来源 | 单位 | 患者 |
|---|---|---|---|---|
| `integration_v2.zarr` | 4,720,931 | 72 | 1,258 | 未在本次统计 |
| `tme_v1.zarr` | 3,347,659 | 70 | 1,201 | 971 |
| `tme_v1` 中 `covarnet_v1_include` 为真 | 2,980,723 | 70 | 1,191 | 966 |

- `integration_v2.zarr` 没有恶性判定列，恶性与微环境细胞都在。
- 逐来源比较两个对象，细胞数差值为 1,373,272。`docs/MALIGNANCY_TME_V1.md` 记录恶性细胞 1,214,740；加上 GSE179994（122,793）、GSE182434（13,161）和 GSE189357 的 3 个 AIS 样本（21,608）后与差值相差约 1,000，没有进一步对账。

### 2. `tme_v1` 的癌种与谱系覆盖（`covarnet_v1_include` 为真）

- 27 个癌种（`analysis_main`），37 个 OncoTree 代码。15 个癌种只有 1–2 个来源。
- 治疗状态未知的单位 567/1,201；取样部位原发 1,007、转移 148。
- 区室：T/NK 1,454,517；髓系 707,683；B/浆 354,587；unresolved 353,834；基质 272,416；内皮 155,277（全对象口径）。
- 每个谱系至少 20 个细胞时：T/NK、髓系、B/浆三者齐全 765 单位（664 名患者）；再加基质 546；再加内皮 451 单位（414 名患者、62 个来源、25 个癌种）。门槛 50 个细胞时五谱系齐全 251 单位。
- 五谱系齐全（≥20）且患者数 ≥20 的癌种 7 个：头颈鳞癌 62、乳腺癌 56、结直肠癌 53、肾细胞癌 33、胃癌 33、非小细胞肺癌 29、胰腺导管腺癌 22。≥10 的 13 个。
- 原发且未治疗、五谱系齐全的单位 169 个。
- 约 155 名患者有 2 个以上单位。

### 3. 基质加内皮占比低的来源

| 来源 | 癌种 | 基质+内皮 | 已有决定记录 |
|---|---|---|---|
| GSE162025 | 鼻咽癌 | 0.0% | 有（2026-11-04，保留：只做活细胞分选） |
| GSE161277 | 结直肠癌 | 0.5% | 无 |
| GSE288479 | 肺腺癌 | 1.2% | 无 |
| GSE207422 | 非小细胞肺癌 | 1.4% | 无 |
| GSE201347 | 胃癌 | 3.4% | 有（保留：只去死细胞） |
| GSE189903 | 肝癌/胆管癌 | 3.4% | 有（保留；冻存） |

8 个肺癌来源中 7 个的基质加内皮占比低于 6%。

### 4. 来源检索 v4

- 检索 11 个目标，筛后 979 行，见 [candidates_raw_v4.tsv](../../../inventories/source_search/v4/candidates_raw_v4.tsv) 和 [search_log_v4.json](../../../inventories/source_search/v4/search_log_v4.json)。
- 读了 38 个编号的 GEO 记录。预判见 [candidates_curated_v4.tsv](../../../inventories/source_search/v4/candidates_curated_v4.tsv)（A 级 8 个），判定见 [candidates_detailed_check_v4.tsv](../../../inventories/source_search/v4/candidates_detailed_check_v4.tsv)。
- A 级：GSE316275、GSE241934、GSE123902（肺）；GSE181294、GSE324131（前列腺）；GSE307231（卵巢）；GSE193581（甲状腺）；GSE326201（肝）。
- 子宫内膜癌在 GEO 上没有新的合格系列。

## 解释

- 去除了分选来源的图谱是整合数据集 v2 及其下游 TME v1；下游模块分析实际使用 TME v1。
- 按现有规则合格的来源仍可能接近纯免疫数据。MOFAcell 的五谱系视图可用样本约为 451 个单位，而不是 1,201 个。

## 假设（未验证）

- GSE307231 与现有 GSE165897 同属 DECIDER 队列、可能有患者重叠：依据是记忆，没有核对。
- 头颈鳞癌和皮肤黑色素瘤没有“原发、未治疗、五谱系齐全”的单位，推测是治疗状态多为未知。

## 未验证内容

- v4 的全部判定只依据 GEO 记录，没有读原文方法，没有下载数据。深度、基因数和基质比例三项无法在下载前评估。
- GSE161277、GSE288479、GSE207422 的样本制备方法没有查。
- 恶性细胞的逐细胞标签存放位置没有查。
- GSA、EGA、ArrayExpress、CELLxGENE 没有检索。

## 修改过的文件

- 新增 `inventories/source_search/v4/` 下四个文件。
- 新增本日志。
- 没有修改 `STATUS.md`、`TODO.md` 或其他索引。

## 建议的下一步

1. 对 8 个 A 级候选逐个读原文方法，按 2026-11-04 的格式补决定记录。
2. 补查 GSE161277、GSE288479、GSE207422 的制备方法。
3. 决定是否对“CD45 阳性与阴性两个组分都提供”的数据（GSE180661，41 名患者）放宽规则。
4. 子宫内膜癌和鼻咽癌到 GEO 以外的数据库检索。

## 建议的 commit message

```text
Add source search v4 and TME v1 lineage-coverage log (2026-12-07)
```
