# Atlas31 v1.4 跨癌种复核

2026-12-23 10:18 UTC / 18:18 UTC+8 开始。用户要求在图谱新发现上继续分析，重点泛癌、空间及临床衔接。work 初始干净，git fetch 后快进 5f15bed1。查 origin/main 的 GUARDRAILS、annotation、gene-space、stats、modules、server、ADR-0009、发布说明、项目首页、STATUS、ROADMAP、TODO、当日 daily/task、下游与 cluster13 记录和 matrices.py。通过 SSH、squeue、ls 核实已有正式拟合、通讯、空间与并行 ICI 任务，未发现同项跨癌种复核。只读输入 SHA256 前缀 state 3752397fc8cd、cluster 364605e9c173。按[方案](../../../docs/ATLAS31_V14_PANPAIRS_20261223.md)先提交规则，后运行，独立目录仅回传汇总。建议提交 Freeze v1.4 patient-level cross-cancer checks。

10:22 UTC / 18:22 UTC+8。8f70a635 已推送并核实。独立目录 atlas31_v14_panpairs_20261223_1019，sbatch 30183 COMPLETED，原表 SHA256 前缀 1bf53144d5fa、8468821fa8e7、3adc60b00158，回传一致。HYPO 12/12 正向，追加条件检出与分母诊断，先写规则。单测最初手填的 Holm 最后一个期望误为 1，按逐步调整应为 .99，改测试后 5/5 通过，分析程序未动。

10:25 UTC / 18:25 UTC+8。762faba1 已推送并核实。30184 COMPLETED。检出诊断、分层、支持数原表摘要 658497200b5c、180dc31b8879、72b7ac7b554a 与回传一致。脚本 panpairs 与 pan_detection 摘要 d4ff8c44b9ac、8ab51bd670d8。使用 scanpy Python，sacct、sha256sum、git diff、python test_panpairs.py、plot_panpairs.py、分层反算及目视核图。主作业有 pandas 分组 API 未来兼容提示。全库 bash scripts/validate_repository.sh 仍有旧大图、10 张旧 TSV、旧链接等共 12 错 1 警告。增量另查隐私、链接和列数。新增六张汇总、热图、脚本、运行与 daily，GUARDRAILS 及 stats 增 G-47。详见[结论与复现](../../../runs/20261223_atlas31_panpairs.md)。未验证外部组织邻近、因果或临床增量。下一步比较共同梯度和区内剩余邻近。建议提交 Report Atlas31 cross-cancer state pairs and detection sensitivity。
