# Gemini ICI L4 执行只读审计

- 用户要求：仔细阅读 Gemini 正在推进的进程、代码流程和运行逻辑，分析研究可靠性。
- 开始状态：独立 worktree，基于 `bcd4485b`；不触碰原工作区修改。此前完成新图谱/文献计划，此次进入实际服务器执行审计。
- 初始计划：读取最新 guardrails/相关卡片、冻结合同、P0与任务日志；只读检查科学进程；按真实代码追踪 P1/P2/P3/P4；用脱敏合成数据复现风险。
- 事件/取证时间：2026-12-25 10:02:02 UTC /18:02:02 UTC+8 为主要服务器快照；本任务不把其后持续运行状态当成已验证。
- 已检查：AGENTS、README/STATUS/ROADMAP/TODO、GUARDRAILS 和统计/模块/测量/注释/服务器相关卡片；prereg、feature contract、cohort/power 表、Gemini execution log；服务器16份真实 Python/R 源文件，见 SHA 清单。科学输入矩阵与患者行未导出。
- 命令：配置的 SSH 跳板执行 stdlib 只读 collector；读取自身授权进程、运行目录源码、目录状态；本地 AST 提取函数；合成运行器；`git status/diff`、仓库验证及链接/隐私检查。公开目录使用逻辑路径，不保存真实服务器路径。
- 已观察结果：P1、P2a、P2b 当时在跑，P3/P4 尚无输出。CoVarNet 交集 cosine 1.0 对比并集 .00933；失败结构且缺失 gene-null 可被最终确认；原始配对差 .1 在现函数变为 .318694；2基因 signed side 被接受；公开功效表绘图触发 AttributeError。
- 其他代码风险：DIALOGUE 结构检验未按 MCP/设计校正、基因背景算子不一致、失败 fit 分母、自动删除模型/训练输入、探索 rank 升级和 OOF 三对匹配不完整。详情及建议集中于[报告](../../../docs/reviews/ICI_L4_GEMINI_EXECUTION_REVIEW_20261225.md)。
- 变更：新增审计报告、SHA 清单、最小源码片段、合成运行器与输出；统计卡补充通用教训；daily/TODO 增加入口。不修改科学执行脚本、合同、结果或任务进程。
- 验证：合成运行器全部断言通过。仓库完整验证结果另见下文；审计新文件进行 diff、相对链接与隐私检查。
- 失败尝试：远端旧 Python 不支持 removeprefix，改为兼容写法后首次采集成功；二次扩展采集的流式 JSON 未结束时解析失败，未作为科学证据使用。后续二次连接持续无新数据，状态未据其更新；核实本地 SSH 进程身份后仅结束该审计连接（exit255），未向科学作业发送信号。
- 未验证：全量矩阵独立重算、最终科学效应/模块/p/q；当前作业最新结束状态；训练模型实际删除范围；PYTHONHASHSEED 启动环境。自动删除为代码路径证据，不等于所有模型已观察到删除。
- 下一步：先保留原始模型与训练变换，修复准入/稳定性/null/失败分母和原始 CD8 估计对象，版本化重算下游；仅缺失原始训练产物时考虑重拟合。此次没有代为停止或清理作业。
- 建议提交：`docs: audit running ICI L4 Gemini pipeline with counterexamples`。
- 完整检查结果：`validate_repository.sh` exit1，12 errors/1 warning，均为原有大图、10份旧 TSV 列宽、旧文档断链及内部路径提示；没有本任务文件。新报告/日志相对链接、16份源码中 Python 的 AST、合成断言、新产物隐私模式和 `git diff --check` 通过。完整验证输出留在本地，不上传旧路径明细。
