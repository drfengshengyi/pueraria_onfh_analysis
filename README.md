# 基于可解释机器学习的葛根成分与骨血管内皮分子指标优选——以酒精相关股骨头坏死为例

Interpretable machine learning to prioritize Pueraria root constituents and molecular readouts in bone vascular endothelial cells—a case study of alcohol-associated osteonecrosis of the femoral head

本仓库提供 v24 随稿分析代码、公开数据的衍生输入及 [S1–S9 共 61 张表](results/table_index.tsv)。研究从葛根素、大豆苷和大豆苷元与 32 个候选靶点的 96 个组合出发，考察骨血管内皮细胞的表达状态怎样帮助选择后续实验的成分和分子指标。

## 如何核对主要结果

| 研究问题 | 对应资料 |
|---|---|
| 学习到的 6 个表达程序与 8 个固定功能面板分别覆盖哪些关联？ | [S8a 阈值与覆盖范围](results/tables/S8a_coverage.tsv) · [S9d 外部比较](results/tables/S9d_program_panel_comparison.tsv) |
| PPARG 与程序得分的关联在不同供者和内皮亚群中如何变化？ | [S8b 供者内相关](results/tables/S8b_donor_pparg.tsv) · [S8c 配对比较](results/tables/S8c_paired_comparisons.tsv) · [S9b 供者敏感性](results/tables/S9b_donor_sensitivity.tsv) |
| 大豆苷元与 PPARγ 这条线索有哪些证据？ | [S1b 实验条件与作用方向](results/tables/S1b_direction_evidence.tsv) · [S8f 全部 96 个组合](results/tables/S8f_compound_decisions.tsv) |
| 增加条件置换次数后，图 8 的结果怎样变化？ | [S3i 图 8 数据](results/tables/S3_external_figure8_source.tsv) · [S8e 检验结果](results/tables/S8e_common_background.tsv) · [S9f 置换精度](results/tables/S9f_conditional_precision.tsv) |

以 P3 前 100 个高载荷基因为例，1,535 个基因共同背景下的 20 万次条件置换显示，骨微血管内皮细胞接受氢化可的松处理后的 BH 校正 q 值为 0.0635，主动脉瓣内皮细胞在 oxLDL 暴露下敲低 PPARG 后为 0.00168。前一实验的 8 名供者中心化响应均为正，按供者配对的符号翻转检验得到 q = 0.0129。条件置换考察实际基因权重下的响应在随机参照中的位置，配对检验则以供者为单位。

患者数据来自 [SRP361778 对应的公开处理后矩阵](https://doi.org/10.6084/m9.figshare.19243722)，共纳入 2,437 个候选内皮细胞。外部内皮实验分别来自 [GSE60332](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60332) 和 [GSE206927](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206927)。[GSE226627](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE226627) 提供 MCF-7 细胞接受大豆苷元或大豆苷处理的组级响应。大豆苷元对骨血管内皮细胞的直接作用仍需实验验证。

## 复算 v24

在仓库根目录运行。核对环境为 Python 3.14.6 和 NumPy 2.5.1。

```bash
python -m pip install -r environment/requirements-v24.txt
python -B validation/validate_repository.py
python -B validation/check_v24.py
```

第一项检查覆盖 61 张表、79,746 行数据和随稿文件的 SHA-256。最后一条命令复算 S8a–S8f 和 S9a–S9e 共 11 张表。要一并复算两套基因背景的 20 万次条件置换和共同背景的独立随机序列，改用下列命令，共核对 15 张表。

```bash
python -B validation/check_v24.py --full
```

[本次逐表复算记录](validation/v24_recalculation.tsv) 列出 15 张表的行数和 SHA-256。复算采用已保存的程序权重、留出供者得分及公开表达数据子集，使用临时目录，保留仓库中的原表。分步导出结果、原始数据准备和 NMF 重训见 [复现说明](REPRODUCE.md)。[随稿说明](docs/supplement_v24.txt) 逐表给出变量含义和分析方法。

## 文件与版本

| 路径 | 内容 |
|---|---|
| [reproduce/](reproduce) | 4 个随稿脚本和 11 份衍生输入 |
| [results/tables/](results/tables) | v24 的 S1–S9 表，S6f 采用 gzip 压缩 |
| [scripts/](scripts) · [frozen_inputs/](frozen_inputs) | 原分析脚本和 13 份小型输入 |
| [data/](data) · [environment/](environment) | 大型发现队列数据的来源、准备步骤和分阶段依赖 |
| [provenance/](provenance) · [validation/](validation) | 文件来源、校验清单和数值核对工具 |
| [protocols/](protocols) · [results/audits/](results/audits) | 原分析协议和历史核查记录 |

[首版仓库](https://github.com/drfengshengyi/pueraria_onfh_analysis/tree/3e2eb0e860309638cbbe1291fc277dbf80e80a7e) 和 `results/external_baselines/` 保留初始 2,000 次置换记录。v24 的图 8 和 S9d 使用 S9f 中的 `primary_200000`。S9a–S9e 为事后探索分析。

## 原分析脚本

| 分析 | 原脚本 |
|---|---|
| 统一身份导出 | `scripts/export_uniform_identity.R` |
| 主 NMF、LODO 与候选关联 | `scripts/run_state_feasibility.py` |
| 供者等权全细胞敏感性 | `scripts/run_weighted_all_cells_sensitivity.py` |
| 可靠关联后处理 | `scripts/postprocess_reliable_associations.py` |
| 连续身份敏感性 | `scripts/run_continuous_identity_sensitivity.py` |
| 外部程序桥接与条件参照 | `scripts/bridge_external_programs.py`、`scripts/external_program_specificity.py` |
| 14 种表示的共同背景比较 | `scripts/external_baselines/run_external_baselines.py` |
| 固定身份标志与门槛核查 | `scripts/identity_check/run_identity_check.py` |
| 葛根成分响应评分 | `scripts/score_direct_compound_responses.py` |
