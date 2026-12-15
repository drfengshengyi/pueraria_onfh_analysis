# 复现说明

## v24 随稿分析

在仓库根目录使用单独的 Python 环境。复算测试使用 Python 3.14.6 和 NumPy 2.5.1。静态校验只用 Python 标准库。

```bash
python -B validation/validate_repository.py
python -m pip install -r environment/requirements-v24.txt
python -B validation/check_v24.py
```

静态校验读取 [表索引](results/table_index.tsv) 和 [校验清单](provenance/v24_SHA256.txt)。快速复算沿用 S3a 的条件置换结果，重算 S8 的 6 张表和 S9a–S9e。要从保存的分层、表达量和权重重做条件置换，运行下列命令。

```bash
python -B validation/check_v24.py --full
```

该命令并行运行三个置换任务，每个任务执行 200,000 次置换。程序在临时目录生成 S6a、S3a、S3i 和独立随机序列的结果，再生成 S9f、S8a–S8f 和 S9a–S9e。下游脚本读取刚刚核对通过的上游表。程序先逐字节比较，若文本格式存在差异，则按原行列顺序核对表头、字段和数值。小数采用相对容差 1e-10、绝对容差 1e-12，整数计数及文字标签要求完全一致。结束时显示 `PASS: 15 tables checked`。

### 保留每一步的输出

下列命令直接调用随稿脚本，结果写到 `reproduce/recalculated/`。同名输出在重跑时更新，随稿原表保留在 `results/tables/`。直接运行时，S8、S9 和精度汇总脚本读取随稿的上游表。若要让重算结果逐步传递到下一步，请用上面的 `--full` 命令。

```bash
python -B reproduce/recalculate_permutations.py
python -B reproduce/recalculate_permutations.py --check-seed
python -B reproduce/summarize_precision.py
python -B reproduce/recalculate.py
python -B reproduce/recalculate_S9.py
```

| 数据与任务 | 随机种子 | 结果 |
|---|---|---|
| 1,500 个特征基因，图 6、7 | 20261028 | S6a，每套权重校正 18 项 |
| 1,535 个共同背景基因，图 8 | 20261201 | S3a、S3i，每套权重校正 42 项 |
| 共同背景的独立随机序列 | 20261214 | `S3a_check_seed.tsv`，与初始序列和主结果一起汇入 S9f |

用 `--background 1500` 或 `--background 1535` 可单独重跑一套背景，`--save-null` 另存原始置换分布。脚本检查主序列前 2,000 次的结果。S3b、S6b 枚举 8 名供者的 256 种符号组合。供者配对检验与条件置换采用各自的校正范围，具体见 [随稿说明](docs/supplement_v24.txt)。

以上步骤使用 `reproduce/inputs/` 下的 11 份输入和随稿表中的程序权重等数据。它们从已拟合的留出供者得分开始。若需从计数矩阵重新估计 NMF 程序，按下面的原分析流程准备数据。

## 原分析及初始 2,000 次置换归档

[原始版本](https://github.com/drfengshengyi/pueraria_onfh_analysis/tree/3e2eb0e860309638cbbe1291fc277dbf80e80a7e) 保留原分析环境和执行记录。`results/external_baselines/`、`docs/S3_table_code_index.tsv` 及原冻结协议用于核查初始结果。引用 v24 结果时请使用 `results/table_index.tsv`。

### 1. 验证范围

原流程的核验包括 5 项合成测试、24 行成分响应、14,768 行基因贡献和 1,120 个外部评分。`validation/run_bounded_checks.py --rerun` 会替换 `validation/current_run/` 和相应的本地报告。原始审计记录保存在 `results/audits/` 和 `protocols/`。重训另需公开原始数据、供者 RDS 和全细胞 QC 输入。

### 2. 环境

原科学计算记录为 Python 3.10.12、NumPy 2.2.6、SciPy 1.15.3、pandas 2.3.3、scikit-learn 1.7.2；另需 threadpoolctl。建议使用独立的 Python 3.10 环境：

```bash
python3.10 -m venv .venv
source .venv/bin/activate        # Windows PowerShell 可用 .venv\Scripts\Activate.ps1
python -m pip install -r environment/requirements-recorded.txt
```

原始 GEO 成分预处理还需 openpyxl；绘图依赖见 `environment/`。R 统一身份导出环境见 `protocols/R_sessionInfo.txt`。验证报告单列运行核验时使用的软件版本。

### 3. 成分响应及初始外部评分核验

```bash
python -B validation/validate_repository.py
python -B validation/run_bounded_checks.py --rerun
```

成分响应的独立命令为：

```bash
python -B scripts/score_direct_compound_responses.py   --v7-root frozen_inputs/feasibility_v7   --matrix frozen_inputs/application_v8/inputs/GSE226627_gene_log2response.tsv.gz   --metadata frozen_inputs/application_v8/inputs/GSE226627_response_metadata.tsv   --out rerun/compound
```

该命令只重算组级成分响应，不重训 NMF。历史协议中的成分元数据为 1,441 字节，冻结评分输入为 1,553 字节，v24 的 S6g 补充实验注释后为 1,710 字节。响应矩阵和权重哈希一致，评分脚本只对元数据记录哈希、不用其列参与数值计算。详见 `provenance/metadata_version_note.md`。

外部归档结果的独立审计不重做置换，也不需要大型计数矩阵：

```bash
python -B scripts/external_baselines/audit_external_results.py   --v7-root frozen_inputs/feasibility_v7   --results results/external_baselines   --out rerun/external_audit
```

公开副本仅对归档 `protocol.json` 的绝对路径脱敏，并相应更新 `output_manifest.tsv` 中该文件的哈希；其余归档结果文件保持原样。审计会逐项核对公开清单。

### 4. 准备完整输入

按 `data/README.md` 核对来源并取得以下 3 个文件：

```text
frozen_inputs/feasibility_v7/inputs/counts.mtx
frozen_inputs/feasibility_v7/inputs/gene_metadata.tsv
frozen_inputs/feasibility_v7/inputs/cell_metadata.tsv
```

这些文件被 `.gitignore` 排除，不应提交到 GitHub。其余 13 份小型输入已经在 `frozen_inputs/` 中，哈希见 `provenance/inputs.tsv`。

### 5. 主分析与外部分析依赖链

以下 Bash 示例在仓库根目录执行，所有新结果写入已忽略的 `rerun/`。先创建工作副本，避免覆盖冻结输入：

```bash
V7=rerun/feasibility_v7
V8=rerun/application_v8
mkdir -p "$V7" "$V8/inputs"
cp -R frozen_inputs/feasibility_v7/inputs "$V7/inputs"
cp frozen_inputs/application_v8/inputs/* "$V8/inputs/"
CODE=scripts
```

依次运行：

```bash
python -B "$CODE/run_state_feasibility.py" --input-dir "$V7/inputs" --targets "$V7/inputs/frozen_candidate_genes.tsv" --output-dir "$V7/results/state_01"

python -B "$CODE/run_weighted_all_cells_sensitivity.py" --input-dir "$V7/inputs" --main-results "$V7/results/state_01" --output-dir "$V7/results/weighted_01"

python -B "$CODE/postprocess_reliable_associations.py" --main-results "$V7/results/state_01" --weighted-results "$V7/results/weighted_01" --output-dir "$V7/results/reliable_01"

python -B "$CODE/run_continuous_identity_sensitivity.py" --input-dir "$V7/inputs" --v7-results "$V7/results/state_01" --v7-reliable-results "$V7/results/reliable_01" --v7-script "$CODE/run_state_feasibility.py" --output-dir "$V8/results/state_01"

python -B "$CODE/bridge_external_programs.py" --weights "$V7/results/state_01/program_gene_weights.tsv" --baselines "$V7/results/state_01/predefined_gene_sets.json" --bone "$V7/inputs/GSE60332_gene_log2ratio.tsv.gz" --pparg "$V7/inputs/GSE206927_gene_tpm.tsv.gz" --candidates "$V7/inputs/frozen_candidate_genes.tsv" --out "$V7/results/external_bridge_01"

python -B "$CODE/external_program_specificity.py" --v7-root "$V7" --out "$V8/results/external_specificity_01" --permutations 2000 --seed 20261028

python -B "$CODE/score_direct_compound_responses.py" --v7-root "$V7" --matrix "$V8/inputs/GSE226627_gene_log2response.tsv.gz" --metadata "$V8/inputs/GSE226627_response_metadata.tsv" --out "$V8/results/compound_02"
```

主协议的 k=3–6、5 次初始化、1,500 特征和种子等参数见 `protocols/nmf_protocol.json`。不要把一次有界成分复算描述成上述全链条已经重跑。

### 6. 共同背景外部比较（初始 2,000 次置换）

准备第 4 节的大型输入并完成第 5 节主分析后：

```bash
python -B scripts/external_baselines/test_external_baselines.py
python -B scripts/external_baselines/run_external_baselines.py   --v7-root "$V7"   --out rerun/external_baselines/results_01
```

该脚本固定使用 2,000 次置换和种子 20261201，并核对核心输入及科学核心哈希。输出应再交由 `audit_external_results.py` 独立复核。绘图入口为 `render_external_comparison.py`，精确参数可用 `--help` 查看。

### 7. 固定身份标志与门槛核查

完成主分析和连续身份分析后：

```bash
python -B scripts/identity_check/run_identity_check.py   --project-root .   --input-dir "$V7/inputs"   --v7-results "$V7/results/state_01"   --v8-results "$V8/results/state_01"   --protocol scripts/identity_check/protocol.json   --output-dir rerun/identity_check/results

python -B scripts/identity_check/render_identity_figure.py --directory rerun/identity_check
```

这一步需要大型计数矩阵。相关历史结果见 S4。

### 8. 从供者 RDS/QC 开始

`export_uniform_identity.R` 读取原项目的 `execution_v2/data/figshare_19243722/rds/` 和 `execution_v2/single_cell/per_donor/`。恢复该布局后：

```bash
Rscript scripts/export_uniform_identity.R "$SOURCE" rerun/identity_export
```

`validate_export.R` 是原导出核查脚本。源 RDS、全细胞 QC 和源数据下载缓存不在本仓库中；只提供公开处理后计数压缩包并不等于已经恢复上述 R 输入布局。

### 9. 预处理与归档脚本

- `prepare_direction_matrices.py`、`prepare_compound_matrices.py` 是真实预处理代码，但按原目录读取 `source_cache` 或源工作簿。原始缓存未打包，需在独立工作目录按脚本顶部路径定义恢复输入。
- `freeze_candidates.py`、`compile_application_evidence.py` 保留原项目相对路径，用于追踪候选及药理证据编译。运行前须按脚本和 `provenance/original_source_file_index.tsv` 恢复原布局。
