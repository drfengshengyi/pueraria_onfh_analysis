# 利用可解释机器学习优选酒精相关股骨头坏死研究中的葛根成分与骨血管内皮细胞分子指标

Interpretable machine learning to prioritize Pueraria root constituents and molecular readouts in bone vascular endothelial cells for research on alcohol-associated osteonecrosis of the femoral head

本仓库提供 **v27** 的分析代码、公开数据的衍生输入和 [S1–S10 共 76 张结果表](results/table_index.tsv)。研究比较葛根素、大豆苷和大豆苷元的药理证据，用非负矩阵分解（NMF）识别患者内皮细胞中共同表达的基因，再将 6 个表达程序与 8 个预定义功能基因集逐一比较，为后续研究选择细胞亚群和分子指标。

## 从结果到分析

| 问题 | 数据与核对入口 |
|---|---|
| 为什么选择大豆苷元研究 PPARγ？ | [受体与酶活性证据](results/tables/S1b_direction_evidence.tsv) · [3 种成分与 32 个靶点的 96 个组合](results/tables/S8f_compound_decisions.tsv) |
| 单独分析动脉样内皮细胞带来什么信息？ | [同一供者内的相关](results/tables/S8b_donor_pparg.tsv) · [亚群配对比较](results/tables/S8c_paired_comparisons.tsv) |
| 哪些指标在患者细胞中与 PPARG 相关，敲低 PPARG 后又有怎样的响应？ | [表 1 对照数据 S9h](results/tables/S9h_screen_and_perturbations.tsv) · [S9 工作簿](results/Table_S9_exploratory.xlsx) |
| 去除与炎症黏附面板共有的 4 个基因后，P3 的关联如何变化？ | [患者重计分 S9g](results/tables/S9g_P3_rescoring.tsv) · [共同注释基因的检出情况 S9i](results/tables/S9i_joint_annotation_detection.tsv) |
| 哪些 GO 生物学过程在多个程序中富集？ | [图 1E、F 的全部数据 S10l](results/tables/S10l_plot_data.tsv) · [S10 工作簿](results/Table_S10_GO_BP.xlsx) · [注释来源与校验值](reproduce/GO_BP/inputs/provenance.json) |
| 置换次数和随机序列对结果有何影响？ | [图 8 数据](results/tables/S3_external_figure8_source.tsv) · [20 万次条件置换与独立随机序列 S9f](results/tables/S9f_conditional_precision.tsv) |

## 如何理解 P3 的优先级

6 名患者共有 2,437 个候选内皮细胞。按留一供者法分型后，4 名供者的 319 个动脉样内皮细胞纳入主要比较。对这 4 名供者，PPARG 表达量与 P3 得分的中位偏秩相关系数在动脉样内皮细胞中为 −0.200，在其余内皮细胞中为 −0.006。按全队列模型分型的 335 个细胞用于另一次重拟合比较。

在 14 项指标中，P6 仅有 3 名供者可评价。P1、P3、P5 和缺氧/糖酵解面板达到患者关联筛选标准。事后对照这 4 项指标，在氧化低密度脂蛋白暴露的主动脉瓣内皮细胞中敲低 PPARG 后，只有 P3 的中心化响应通过多重校正（0.0866，BH q = 0.00168）。q 值沿用完整的 42 项条件置换检验。炎症黏附面板也有明显的敲低响应，患者关联未达筛选标准。P5 在患者中的关联较强，在供者等权重拟合后减弱，列为补充指标。

采用 P3 前 100 个基因重新计分，PPARG 与 P3 的中位相关系数为 −0.197。去除 ICAM1、SELE、TNFAIP3 和 CXCL8 后，按其余 96 个基因重新归一化权重，保持 1,535 个基因的中心化背景不变，中位相关系数为 −0.193。

GO 分析解释全队列参考程序的基因组成。P3 的细胞迁移调控条目富集 2.15 倍（26/95，BH q = 0.0168），26 个基因中有 12 个兼具细胞黏附注释。GO 敏感性分析同时从候选名单和背景中去除 4 个重叠基因，富集倍数为 2.01（23/91，BH q = 0.0650）。图 1E 的气泡面积与富集倍数成正比，图 1F 展示主分析与 4 种敏感性分析。

## 复算 v27

在仓库根目录运行以下命令。校验脚本将临时生成的结果逐表与归档值比较。

```bash
python -m pip install -r environment/requirements-v27.txt
python -B validation/validate_repository.py
python -B validation/check_v27.py
```

静态检查覆盖 76 张表、126,882 行数据及 107 个随稿文件的校验值。快速复算核对 26 张表。加入两套背景的 20 万次条件置换及共同背景独立随机序列后，共核对 30 张表。

```bash
python -B validation/check_v27.py --full
```

[复现说明](REPRODUCE.md) 介绍逐步导出、分析环境及原始数据准备。[随稿说明](docs/supplement_v27.txt) 列出数据定义与来源。[复算记录](validation/v27_recalculation.tsv) 列出各表的比较结果。[文件来源](provenance/README.md) 说明 v27 与 [v24 归档](https://github.com/drfengshengyi/pueraria_onfh_analysis/tree/5c679c0effc9f8dee0863eb40717e6a8d9c94e86) 的关系。

## 数据来源

患者单细胞计数矩阵来自 [SRP361778 的公开处理后数据](https://doi.org/10.6084/m9.figshare.19243722)。外部内皮细胞实验分别来自 [GSE60332](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60332) 和 [GSE206927](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206927)。[GSE226627](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE226627) 提供 MCF-7 细胞接受大豆苷元或大豆苷处理的组级响应。大豆苷元对骨血管内皮的直接作用有待实验检验。

GO 采用 [Gene Ontology Consortium 2026-05-19 归档](https://release.geneontology.org/2026-05-19/ontology/go-basic.obo) 和[人类注释](https://release.geneontology.org/2026-05-19/annotations/goa_human.gaf.gz)。注释经人类基因符号映射、筛选和上级条目归并，按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 使用。符号映射资料来自 [HGNC](https://www.genenames.org/about/license/)。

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
