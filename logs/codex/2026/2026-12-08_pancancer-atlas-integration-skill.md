# 2026-12-08 泛癌 scRNA 图谱整合 skill（公开版，0.2-draft）

取证时间：2026-12-08 11:20 UTC（19:20 UTC+8）。工作发生在 2026-12-07 至 12-08，本日志为完成后补录，不代表早期提交时点。

## 用户要求

1. 把泛癌图谱整合的经验整理成一个 skill，先做计划。
2. 纠正：不是直接打包流程；随后进一步明确，目标是公开给社群，参考已有 scRNA 处理类 skill 的写法，结合本图谱遇到的具体问题来写。
3. 加中文版。
4. 补可运行的脚本。
5. 提交到本仓库。

## 开始前的状态

仓库 `main` 与 `origin/main` 一致；有一个与本任务无关的未跟踪目录 `scripts/vascular_niche_ispy2_v1/`，未触碰。

## 检查过的材料

- 本仓库：`docs/INTEGRATION_V2.md`、`docs/MALIGNANCY_TME_V1.md`、`docs/ANALYSIS_READY_ZARR_V1.md`、`scripts/integration_v2/integrate_v2.py`、`scripts/batch_benchmark_v1/*`、`inventories/tme_v1/batch_benchmark_v1/`、`methods/tme-annotation-v2-*`。
- 社群已有 skill 的结构（批次整合、细胞注释、scanpy、scvi-tools、单细胞 QC 等），借用了“何时不该整合”“常见错误：症状/原因/处理”“默认值表”“references 分层”这些写法。

## 产出

新目录 `skills/pancancer-scrna-atlas-integration/`：

- `SKILL.md`（英文，智能体加载、为准）和 `SKILL.zh-CN.md`（中文译本，无 frontmatter）。
- `references/` 六个文件及 `references/zh-CN/` 对应译本：来源准入与元数据、大稀疏矩阵、QC/环境 RNA/恶性细胞、批次整合与基准、注释、验收与记录。
- `scripts/` 六个独立命令行脚本和 `requirements-tested.txt`：
  - `check_sources.py`：准入表；全谱指纹查跨来源重复细胞。
  - `select_hvg_two_pass.py`：逐来源 seurat_v3 排名、合并、剔除技术基因、measured 掩码；小来源合并。
  - `integrate_out_of_core.py`：逐来源归一化、`concat_on_disk`、中心化稀疏 PCA、Harmony、k-NN，写回 zarr。
  - `mixing_metrics.py`：同批次邻居比例、iLISI、标签纯度、图连通性。
  - `readback_check.py`：只读验证。
  - `make_synthetic_sources.py`：合成测试数据。

脚本是对 `integrate_v2.py` 逻辑的通用化重写，不是原脚本；HVG 候选与最终排序规则、技术基因正则按原代码核对过。

## 验证（已观察事实）

在本机临时隔离环境中，用合成数据（6 个来源、10,365 个细胞、每来源基因集合不同）运行：

- 整条链跑通。Harmony 后加权同来源邻居比例 0.993 → 0.202（随机混合期望 0.170），标签纯度 0.999 不变；回读 16 项检查全部通过。
- 反向测试：注入的 5 对跨来源重复细胞全部检出（10 个细胞、5 组）；删去 7 个细胞、计数乘 9 的分片被回读报出；非整数计数、仅 1 个患者、深度超出 1/3–3 倍的分片被准入表报出。
- 分支：三个不足 200 细胞的来源被合并成一个 HVG 批次；`source,sample_id` 双批次变量；h5ad 格式 store；已存在的 store 拒绝覆盖。
- 两套版本都通过，且选出的 800 个 HVG 完全相同：scanpy 1.13.0 / anndata 0.14.0 / zarr 3.4.2，以及 scanpy 1.11.5 / anndata 0.11.4 / zarr 2.18.7（完整固定版本见 `scripts/requirements-tested.txt`）。
- 中英文文件中的数字用脚本比对，差异仅为单位换算；内部链接全部有效。
- 隐私检查：skill 目录内未检出主机名、账号、绝对路径、GSE 编号或人名；含本仓库的公开 URL。

## 失败与修正

- 连接研究服务器被权限系统拒绝，未绕过；因此 skill 的内容只依据本仓库的记录，没有核对服务器现状。
- `mixing_metrics.py` 首次运行因对非字符串数组做字符串运算报错，改用 pandas 字符串方法后通过。
- 旧版本环境先后三次失败，原因都是依赖组合而非脚本：anndata 0.11 无法写入 pandas 3 的字符串列；scanpy 1.11 配 scipy 1.18、scikit-learn 1.9 或 umap-learn 0.6 / pynndescent 0.8 时 `sc.pp.neighbors` 报 `'csr_array' object has no attribute 'getnnz'`。逐一固定版本后通过。这一条已写入 skill 的常见错误表。
- 技术基因剔除规则：合成数据中技术基因没有进入候选，因此只验证了标记正确（MALAT1、MT-CO1、RPS12 被标为 technical），没有验证“进入候选后被剔除”这条路径。

## 未验证

- 这一版脚本没有在真实数据或百万级细胞上运行过；内存与耗时未知。
- 没有 GPU、没有 R：decontX、scATOMIC、inferCNV、scVI、Scanorama、BBKNN、ComBat、scib-metrics、zarr 重分块都没有脚本，只有文字说明。
- CSR 索引超过 2^31 时各库的行为没有证据，文中写为“在你的版本上测试”。
- skill 中的数字来自一次构建（72 个来源、472 万细胞），是例子，不是通用常数。
- 没有在实际智能体会话中做过触发与使用评测。

## 建议的下一步

- 在服务器上用一个真实来源子集（例如 3–5 个来源）跑一次脚本链，记录峰值内存。
- 决定是否另建独立的公开 skill 仓库，或保留在本仓库的 `skills/` 下。

## 建议的 commit message

skills: add public pan-cancer scRNA atlas integration skill 0.2-draft (EN + zh-CN, six references, six scripts tested on synthetic data) (2026-12-08)

## 补充：去除目录、服务器和个人信息（同日）

用户要求：skill 里不要提及任何目录、服务器和用户本人的信息。

- 删除了参考文献末尾指向本仓库的链接（含 GitHub 用户名）。
- 删除或改写了描述计算环境的内容：内存申请量与排队、用户级配额、inode 配额、数组作业、节点类型、测试机的操作系统与架构。保留了与环境无关的事实（峰值内存约 66 GB、文件数 319,665 → 16,164、各方法耗时）。
- 中英文各改 5 个文件，脚本目录改 2 个文件；常见错误表删去“作业排队”一行。
- 复查：对 skill 目录检索 github、用户名、quota、queue、job、server、node 及其中文对应词，无命中。
- 保留未动：脚本自身必需的相对输出布局（`shards/`、`atlas.zarr`）和演示命令中的 `demo/`；“公开仓库里不要放主机名和绝对路径”这一条给读者的通用建议。
- 上一个提交（`aa01e77b`）的历史中仍含原文，按仓库规则不改写历史。
