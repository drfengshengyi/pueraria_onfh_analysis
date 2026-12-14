# 葛根活性成分与 ONFH 骨内皮状态的计算分析

本仓库保存一项葛根活性成分研究所用的真实分析脚本、冻结输入、结果表、运行协议和数值审计。研究以葛根素、大豆苷和大豆苷元为药理入口，对 3 个成分 × 32 个候选靶点的 96 个组合进行证据整理，并连接骨内皮单细胞状态、外部扰动和成分转录响应。

## 先看边界

- 直接成分响应表 S6e/S6f 只涉及**大豆苷元和大豆苷**的 GSE226627 组级数据；不包含葛根素的直接成分响应矩阵。
- 成分数据来自 MCF-7 细胞，用于跨情境的描述性响应评分，不是骨内皮中的成分处理实验，也不证明靶点介导或 ONFH 预防效果。
- 原始发现队列的 `counts.mtx`、基因元数据和细胞元数据不随公开仓库再分发；来源、文件名和哈希见 `data/README.md`。
- 本仓库尚未绑定 GitHub 永久链接，也未附加许可证。公开前请由作者选择许可证并核对外部数据使用条款。

## 目录

| 路径 | 内容 |
|---|---|
| `scripts/` | 原科学 Python/R 脚本；身份核查与外部比较位于各自子目录 |
| `frozen_inputs/` | 13 份经哈希校验的小型科学输入，按 v7/v8 依赖布局保存 |
| `results/tables/` | 49 张完整结果表，含候选证据、关联、外部比较和成分响应 |
| `results/external_baselines/` | 外部共同背景比较的完整归档输出及置换零分布 |
| `results/audits/` | 原研究的历史审计记录，不等同于本次重新执行 |
| `protocols/` | 冻结协议与原运行环境记录；公开副本仅脱敏绝对路径 |
| `validation/` | 仓库自检、5 项合成测试和有界数值复算工具及报告 |
| `provenance/` | 代码、输入、结果表哈希和公开副本脱敏记录 |
| `docs/` | 方法、表索引及 S3/S4 分析说明 |
| `data/` | 公开数据入口与大型原始输入的准备方法 |
| `environment/` | 原科学计算版本记录及预处理、绘图依赖说明 |

## 最快的核验方式

安装 `environment/requirements-recorded.txt` 中的核心依赖后，在仓库根目录运行：

```bash
python -B validation/validate_repository.py
python -B validation/run_bounded_checks.py --rerun
```

第一条检查文件哈希、49 表行数、Python 语法、路径/凭据样式和文件大小。第二条实际执行 5 项合成测试，重新计算 24 行成分程序响应与 14,768 行基因贡献，并独立复核 1,120 个外部评分及 BH/BY 校正族。`--rerun` 只替换该脚本自己生成的验证报告。

这些检查**不等于完整科学复现**：本轮不重训 NMF、不重新进行 2,000 次外部置换，也不重跑需要大型计数矩阵的身份门槛分析。当前结果与历史记录分别保存。

## 复现路线

1. **使用包内小型输入做有界复算**：直接运行上述验证命令，无需下载大型矩阵。
2. **重跑外部比较与身份分析**：按 `data/README.md` 准备 3 个发现队列输入，再按 `REPRODUCE.md` 执行。
3. **从供者 RDS 和全细胞 QC 完整重训**：恢复原 `execution_v2` 输入布局，先运行统一身份导出，再依 `REPRODUCE.md` 的依赖链执行。

候选冻结、药理证据编译及原始 GEO 预处理脚本保留原实现；其中若干脚本使用原项目相对目录或 `source_cache`，不是脱离缓存即可运行的一键下载器。详见 `REPRODUCE.md` 的“预处理与归档脚本”。

## 科学入口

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

`validation/` 中两个工具是本次整理新增的工程核验脚本，不属于原科学分析脚本。原科学脚本保持逐字节不变，哈希见 `provenance/scientific_scripts.tsv`。
