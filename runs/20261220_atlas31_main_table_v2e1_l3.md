# atlas31 主表 v2e1 + L3（2026-12-20）

用户复核后接受 [L3 命名草案](20261220_atlas31_l3_naming_draft.md)，名称和分辨率都不改，据此生成逐细胞主表（只在服务器）。

## 内容
- v2e1 的 132 列全部保留，再加 9 列 L3，共 141 列，2,776,289 行。新增的列：
  - l3_group、l3_res、l3_cluster、l3_name、l3_state；
  - l3_nn_purity、l3_oos_prob、l3_confidence、l3_exclusion_flag。
- 10 个亚谱系的非 QC 细胞有 L3 标签，共 2,375,295 个；QC 细胞和未分组细胞的 L3 列为空。
- 脚本：[master3.py](../scripts/atlas31_l3_mainstream/master3.py)。

## 校验：全部 PASS
- 行数不变，row 唯一；v2e1 的每一列逐列相同。
- 每个 L3 细胞只出现一次；L3 分组与分组表一致；有分组的细胞全部有 L3 标签。
- 每个标签的细胞数与[命名表](../inventories/analysis/2026-12-20/atlas31_l3_mainstream/l3_naming_table.tsv)逐一相等。

## 覆盖与一致性
- 各路由的 L3 覆盖率（含 QC 细胞的分母）：

  | 路由 | 覆盖率 |
  |---|---:|
  | BPlasma | 98.1% |
  | TNK | 86.7% |
  | Myeloid | 82.6% |
  | Stroma | 76.9% |

  见 [覆盖表](../inventories/analysis/2026-12-20/atlas31_l3_mainstream/l3_coverage_by_route.tsv)。
- 与 v2e 父类的对照，见 [交叉表](../inventories/analysis/2026-12-20/atlas31_l3_mainstream/l3_group_by_v2e_parent.tsv)：
  - 停在 TNK 区室一级的 524,860 个细胞，现在都有 L3 标签：CD4T 255,576，CD8T 176,914，NKILC 92,370；
  - v2e 的 TNK.CD8_T 有 96.0% 在 L3 的 CD8T 组，3.7% 在 CD4T 组；TNK.CD4_T 有 96.5% 在 CD4T 组；
  - Myeloid 区室一级的 40,571 个细胞都在 MonoMac 组。
- 高置信比例：DC/Gran 82–89%，CD8T 55%，其余 60–73%。

## 用法（ADR-0005/0006/0007）
- 比例分析和图谱比较以 L3 为主标签。
- 置信度、Mix/doublet/singlesource 标签和排斥性标记都作为列保留，用于敏感性分析，例如排除低置信细胞或问题标签后结论是否改变。
- 功能比较优先用连续分数（States.*、TNKstate.*、CD8score.*）。
- v2e 证据等级层继续作为保守对照。
