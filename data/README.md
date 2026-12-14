# 数据来源与大型输入准备

## 1. 发现队列

发现数据对应 SRP361778，公开处理后整数计数来自 Figshare 条目 19243722 v1。原检查的 API 元数据入口为：

- https://api.figshare.com/v2/articles/19243722

条目中 `prosessed_data_counts.zip` 的大小记录为 795,520,167 字节。文件名拼写沿用来源。原 API 检查中的许可证字段为 `null`，这不能被解释为允许任意再分发；因此本仓库不直接附带原始表达矩阵。下载和使用前请核对来源条目及原研究的使用条款。

完整重跑下列分析需要统一导出后的 3 个文件：

| 放置路径 | 字节数 | SHA-256 |
|---|---:|---|
| `frozen_inputs/feasibility_v7/inputs/counts.mtx` | 116,702,867 | `e94f5d84cb45aab0718d8ce8464e94f4db947ee55206ff9527b752f35b8ca46f` |
| `frozen_inputs/feasibility_v7/inputs/gene_metadata.tsv` | 952,702 | `281bf51eabc4615a4e52fb576e5d600c0b1da96180c579fdb91f6287ce918778` |
| `frozen_inputs/feasibility_v7/inputs/cell_metadata.tsv` | 1,291,863 | `90544e90abe3bda8c2b049387c6928669dd1ab57c2be42f0f38778cfb19488e6` |

这些是原统一身份导出的固定输入，不是直接从压缩包猜测文件名得到的内容。若从供者 RDS/QC 重新开始，请使用 `scripts/export_uniform_identity.R`，不要手工拼接后沿用上述哈希。

## 2. 已包含的小型科学输入

仓库包含 13 份输入，共 4,413,761 字节，均已按原索引校验：

- 冻结候选基因表；
- GSE60332 处理/对照配对 log2 比值矩阵；
- GSE206927 基因 TPM 矩阵；
- GSE226627 大豆苷元/大豆苷组级 log2 响应矩阵及情境元数据；
- 冻结 NMF 载荷、预定义面板、输入清单、LODO 使用量与匹配表；
- 旧外部逐样本评分、连续身份得分和逐供者原效应表。

完整路径、大小和 SHA-256 见 `provenance/inputs.tsv`。这些文件支持当前有界复算；其中冻结模型输出不能被误解为原始训练数据。

## 3. 外部扰动与成分数据来源

- GSE60332：https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60332
- GSE206927：https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206927
- GSE226627：https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE226627

包内矩阵是研究实际使用的处理后版本。原始下载缓存和源工作簿未纳入。需要重做预处理时，应按 `scripts/prepare_direction_matrices.py`、`scripts/prepare_compound_matrices.py` 的源路径和格式要求恢复缓存，不能用包内处理后矩阵反向伪造原始输入。

GSE226627 的实验情境为 MCF-7 细胞，大豆苷元或大豆苷 10 μM 处理 72 h，对照为 0.1% DMSO。该数据不提供骨内皮中的成分处理证据。

## 4. 不应提交的内容

`.gitignore` 已排除大型发现矩阵、工作输出、缓存和 Python 临时文件。公开前仍应再次运行：

```bash
python -B validation/validate_repository.py
```

并检查 Git 暂存区，确认没有原始大矩阵、凭据、云端交接文件、作者管理信息或本机绝对路径。
