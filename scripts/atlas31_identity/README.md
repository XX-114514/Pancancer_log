# atlas31 基因身份层

第一轮（Codex，2026-12-20）写的无损列索引覆盖层。`identity.py prepare` 从 HGNC 完整表抽出已批准符号、Ensembl ID、旧名和别名（文件与抽取结果都校验 sha256）；`identity.py build` 为每个单元的 features.tsv 生成一张映射表（按 features 的 sha256 命名），逐列记录解析结果：approved、previous、alias_only、ambiguous、collision、ensembl、conflict、nonstandard_id、unresolved_id、unknown。`atlas_features.py` 提供读取这些映射的 `Atlas` 类，供分层流程按统一符号取列。

原始矩阵和已训练模型的列顺序不变；映射只在读取时生效。无法唯一解析的列不可用，并在审计表中单列（见 `inventories/analysis/2026-12-20/atlas31_hierarchy_v2/identity_*.tsv`）。

本目录脚本与服务器运行版本一致，只读复制。
