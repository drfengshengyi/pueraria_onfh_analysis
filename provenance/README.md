# 文件来源与版本

## v27 随稿文件

[校验清单](v27_SHA256.txt) 覆盖 107 个随稿文件。源补充包内的 README.txt 移至 [docs/supplement_v27.txt](../docs/supplement_v27.txt)，两份 Excel 移至 results/。其余文件路径与补充包一致。文件内容与 v27 补充包逐字节一致。原始补充包的 SHA-256 为 `cc8573a0f33dbc322a292d3a5bc1a729f27cec058720ea7a46cb72b1d8b569c9`。

- [表清单](result_tables.tsv) 列出 76 张表和 126,882 行数据。原有 61 张表与 v24 一致，新增 S9g–S9i 及 S10a–S10l。S1d 和 S1e 保留早期脱敏处理，现行表按 sha256 列核对。
- [脚本清单](scientific_scripts.tsv) 包含 24 个原分析脚本和 11 个随稿脚本。[输入清单](inputs.tsv) 包含 13 份原有小型输入、11 份衍生输入、4 份 GO 注释快照及来源资料。另有 3 份需从公开来源准备的发现队列文件。
- [复算记录](../validation/v27_recalculation.tsv) 列出运行 validation/check_v27.py --full 后的 30 张结果表。独立 GO 数值核对见 [QA_statistics.txt](../reproduce/GO_BP/QA_statistics.txt)。
- [成分响应元数据](metadata_version_note.md) 说明冻结输入和后续实验注释的区别。原随稿说明中引用的 [5c679c0](https://github.com/drfengshengyi/pueraria_onfh_analysis/tree/5c679c0effc9f8dee0863eb40717e6a8d9c94e86) 是原分析归档，v27 在该版本基础上增加复算资料。

## v24 归档

[历史清单](v24_SHA256.txt) 和 [历史复算记录](../validation/v24_recalculation.tsv) 对应 [v24 提交](https://github.com/drfengshengyi/pueraria_onfh_analysis/tree/5c679c0effc9f8dee0863eb40717e6a8d9c94e86)。历史清单中的 results/table_index.tsv 和其他版本相关文件请在该提交下核对。validation/repository_validation.json 保留原流程的工程测试和有限范围的数值核查。

## 初始归档

`original_source_file_index.tsv` 和 `original_input_source_index.tsv` 的 `packaged` 字段记录初始归档的收录范围。`sanitization.tsv` 记录初版公开副本中的路径替换。外部比较归档的 `protocol.json` 已移除本地绝对路径，`results/external_baselines/output_manifest.tsv` 记录相应的哈希。该目录保留初始 2,000 次置换结果，用于独立核对。
