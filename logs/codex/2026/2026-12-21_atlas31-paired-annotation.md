# Atlas31 配对注释敏感性

2026-12-21 12:00 UTC / 20:00 UTC+8 开始取证。用户要求测量 v13 多注释对今日 CoVarNet、MOFAcell 的影响并筛选有文献支持的方向。起点 work 和 origin/main 均为 09c093e8，工作树干净。计划先锁定版本、固定样本配对，再核对表达层和空间证据。

查阅项目首页、状态、路线、待办、云端和同步说明、ADR-0008、12 月 13 日日志、12 月 21 日 DC 审计、L4 计划、两方法规范及同日运行和快照、服务器 compose 和聚类映射、12 月 8 日 MOFAcell 等。git status、git log、git ls-remote、目录检索、Drive 查询与 squeue 均未定位 v13，已询问路径。未动挂起任务。新建独立私有输出目录，保留旧结果。

[运行及证据](../../../runs/20261221_atlas31_paired_annotation.md)。新增 scripts/atlas31_paired_20261221、汇总图、运行记录、daily 和本日志。初次 sbatch 缺少解释器声明，加入后成功。history 首次在筛选前对零取对数产生警告，改为仅对纳入行取对数后无警告，结果逐项相同。Cloud 代码为格式化副本。未做 v13、自由选秩、全门控、HGNC 重拟合及新空间验证。下步按 v13 的实际归属和可测基因检查。建议提交信息为 Compare atlas31 v1.1 and v1.2 module sensitivity at fixed rank。

12:14 UTC / 20:14 UTC+8 核查。Slurm 29589、29590、29599 正常结束。固定秩配对见运行记录，124/1085 个单元主导模块变化。git fetch 后快进至 0060c89f，保留并发存储记录。git diff、git diff --stat、git diff --cached --check、增量隐私与链接检查、Ruff、Python 语法、bash -n、图形目检通过。bash scripts/validate_repository.sh 全库 12 错 1 警告，均在已有文件（大图、10 个带说明行的 names TSV、旧链接和内部路径提示）。不改动历史材料。
