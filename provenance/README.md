# 文件来源与版本

## v24 随稿文件

[v24_SHA256.txt](v24_SHA256.txt) 列出补充包的 78 个文件。原包的 `README.txt` 在本仓库中对应 [docs/supplement_v24.txt](../docs/supplement_v24.txt)，清单中仅调整了该路径。原包 `Supplementary_Tables_S1-S9.zip` 的 SHA-256 为 `0c5e6106b9e5c17dddf1c980bb59baf9cdf075364de63060d4df49d1bce33d96`。

- [scientific_scripts.tsv](scientific_scripts.tsv) 记录 24 个原分析脚本和 4 个随稿复算脚本的路径、大小与 SHA-256。
- [inputs.tsv](inputs.tsv) 记录 `frozen_inputs/` 的 13 份输入、`reproduce/inputs/` 的 11 份衍生输入及 3 份需从公开来源准备的发现队列文件。
- [result_tables.tsv](result_tables.tsv) 记录 61 张表的行数、大小和哈希。S1d 和 S1e 沿用首版已脱敏的缓存路径。`original_sha256` 对应各行所列的源归档，核对现行随稿表请用 `sha256` 列。
- [metadata_version_note.md](metadata_version_note.md) 说明冻结的成分评分输入与 S6g 实验注释之间的差别。

相对[首版](https://github.com/drfengshengyi/pueraria_onfh_analysis/tree/3e2eb0e860309638cbbe1291fc277dbf80e80a7e)，v24 保留了 42 张表，更新了 S1a、S1b、S1f、S6g 的注释及 S3a、S3i、S6a 的置换结果，新增 S8a–S8f 和 S9a–S9f。现行表号和用途见 [table_index.tsv](../results/table_index.tsv)。

## 初始归档

`original_source_file_index.tsv` 和 `original_input_source_index.tsv` 的 `packaged` 字段记录初始归档的收录范围。`sanitization.tsv` 记录初版公开副本中的路径替换。外部比较归档的 `protocol.json` 已移除本地绝对路径，`results/external_baselines/output_manifest.tsv` 记录相应的哈希。该目录保留初始 2,000 次置换结果，用于独立核对。
