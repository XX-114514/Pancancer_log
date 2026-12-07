# Run: 20261207_5M_module_discovery_env_v1

## Metadata

- Run ID: 20261207_5M_module_discovery_env_v1
- Run type: environment setup + smoke
- Start / end: 2026-12-07 约 19:40 – 20:35 UTC+8（11:40 – 12:35 UTC）；取证时间 2026-12-07 20:35 UTC+8
- Status: completed（环境可用；未读取任何项目数据，无科学结果）
- Host: 分析服务器
- Agent: Claude Code（非 Codex）
- Run root: `${PANCANCER_ROOT}/Project_v5/runs/20261207_5M_module_discovery_env_v1/`

## Objective

为 5M 数据线的多细胞模块发现配置 MOFAcell 与 DIALOGUE 的运行环境，Python 与 R 原版各一套。

## Environments（新建，未改动既有环境）

| 环境 | 内容 |
| --- | --- |
| `mofacell_dialogue` | Python 3.11；liana 1.10.0、muon 0.1.9、mofapy2 0.7.5、mofax 0.3.7（MOFAcell）；pertpy 1.0.3（DIALOGUE 的 Python 移植）；scanpy 1.11.5、anndata 0.12.19、decoupler 2.2.0、statsmodels 0.14.6 |
| `mofacell_dialogue_r` | R 4.4；MOFAcellulaR 0.0.0.9000（saezlab）、MOFA2 1.16.0；DIALOGUE 1.0（livnatje 原版） |

精确版本清单在 run root 的 `env/`（pip freeze、conda explicit、R 包表）。R 版 MOFA2 通过 reticulate 调用 Python 环境的 mofapy2（`use_basilisk = FALSE`）。

## Output validation（合成数据冒烟测试）

合成数据：12 样本 × 3 细胞类型 × 150 细胞 × 300 基因，预埋 1 个跨细胞类型程序。

| 测试 | 结果 |
| --- | --- |
| Python MOFAcell（liana 视图 + MOFA） | 通过；因子与预埋程序 max\|r\| = 1.000 |
| Python DIALOGUE（pertpy） | 通过；3 个细胞类型均输出权重 |
| R MOFAcellulaR + MOFA2 | 通过；max\|r\| = 1.000 |
| R DIALOGUE | 通过；输出 MCP |

## Failures and fixes（已观察事实）

1. 服务器默认 HTTP 代理约 35 KB/s，conda 索引下载失败；改为取消代理直连国内镜像（约 40 MB/s）。
2. 系统 glibc 2.17 / gcc 4.8.5：PyPI 新 wheel 不可用且无法源码编译（numba 失败）；编译型依赖改由 conda-forge 提供。
3. pertpy ≥ 1.5 需要 Python ≥ 3.13；Python 3.11 下得到 pertpy 1.0.3，与 statsmodels 0.15 不兼容，固定 statsmodels 0.14.6。
4. GitHub 大文件在服务器上下载被截断；DIALOGUE 源码在本地下载后去掉示例数据与图片再上传（上游完整包 sha256 `fd92389cfce8f4c303e81acb0ce4b29c3c0ff7396f8b53154dd0ef2ef7781704`）。官方示例数据因此不在服务器上。
5. liana 1.10 的 `adata_to_views` 参数改为 `psbulk_kwargs` / `filter_samples_kwargs`；pertpy Dialogue 要求样本与细胞类型列为 category。

## Not verified

- 未用 DIALOGUE 官方示例数据复现其教程结果。
- 未在真实数据上验证 DIALOGUE（见后续 run）。
