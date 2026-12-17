# Annotation 1 双细胞及恶性证据联合复核

用户要求结合文献笔记推进双细胞与恶性识别。起点 work 9eac12f0 干净。查上次交集日志、V7 doublet provenance、预整合方法、T410、malignancy_source_v1.py、doublet_scores_v1.py、R2、R4 及迁移记录。计划分开审计单细胞和簇，建立独立标记与可逆敏感性分支。

cloud-bio 上从 from_WEHI_20261107 运行，sbatch --mem=28G -t 00:30:00。26722 在 GSE179994 缺 cnv_corr_threshold 时停止，取消无法满足依赖的 26723，保留部分输出不用。缺阈值记 unknown 后重交 26724，依赖任务 26725。新增 scripts/qc_four_v1/{joint,reference,report_joint}.py，分别构建逐细胞标记、核对借用参考、导出非个体汇总。python -m py_compile 通过。

建议提交信息 Audit doublet evidence and malignancy tiers across 72 sources

26724 和扩展汇总 26727 完成（旧汇总 26726 排队时取消）。输出 joint_1797479227。仅取回八张汇总表至 inventories/qc_four_v1/joint。check_joint.py 在本地核验 4720931、30080、10963、R4 和分支计数通过。26725 因单位集合不同中止，检查 JSONL 没有重复 unit；26728 分开记录缺失，不以缺失补零。结果与下一步见 runs/20261217_annotation1_joint.md。未重跑原始算法和模块拟合，未验证真实恶性或双细胞身份。

26728 定位 GSE256326 九个数值样式单位；改为字符串读取恢复严格检查，26729 全部 1258 单位匹配，181 借用。compare_reference.py 核验总量与 439370 个分歧，并按来源比较。仅补取 reference_counts.tsv，逐单位表留服务器。
