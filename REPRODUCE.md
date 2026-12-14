# 复现说明

## 1. 复现层级与证据区分

本仓库区分三类证据：

1. **原包历史记录**：`results/audits/` 和 `protocols/` 保存原研究执行及审计结果。它们不是整理仓库时重新产生的。
2. **当前有界复算**：`validation/repository_validation.json` 记录使用包内输入实际完成的合成测试、成分响应复算和外部评分独立审计。
3. **完整重训**：需要公开原始数据、供者 RDS/QC 和原科学计算环境。本仓库的整理过程没有声称完成这一步。

所有输出目录应为空。浮点文本和 gzip 文件字节可能随库版本或时间戳改变，因此数值比较采用键对齐和容差，不只比较文件哈希。

## 2. 环境

原科学计算记录为 Python 3.10.12、NumPy 2.2.6、SciPy 1.15.3、pandas 2.3.3、scikit-learn 1.7.2；另需 threadpoolctl。建议使用独立的 Python 3.10 环境：

```bash
python3.10 -m venv .venv
source .venv/bin/activate        # Windows PowerShell 可用 .venv\Scripts\Activate.ps1
python -m pip install -r environment/requirements-recorded.txt
```

原始 GEO 成分预处理还需 openpyxl；绘图依赖见 `environment/`。R 统一身份导出环境见 `protocols/R_sessionInfo.txt`。当前整理环境的实际版本只写在验证报告中，不能冒充原科学运行版本。

## 3. 不下载大矩阵的当前核验

```bash
python -B validation/validate_repository.py
python -B validation/run_bounded_checks.py --rerun
```

成分响应的独立命令为：

```bash
python -B scripts/score_direct_compound_responses.py   --v7-root frozen_inputs/feasibility_v7   --matrix frozen_inputs/application_v8/inputs/GSE226627_gene_log2response.tsv.gz   --metadata frozen_inputs/application_v8/inputs/GSE226627_response_metadata.tsv   --out rerun/compound
```

该命令只重算组级成分响应，不重训 NMF。历史协议中的成分元数据为 1,441 字节，当前表 S6g/输入为 1,553 字节；两者哈希不同。响应矩阵和权重哈希一致，评分脚本只对元数据记录哈希、不用其列参与数值计算。详见 `provenance/metadata_version_note.md`。

外部归档结果的独立审计不重做置换，也不需要大型计数矩阵：

```bash
python -B scripts/external_baselines/audit_external_results.py   --v7-root frozen_inputs/feasibility_v7   --results results/external_baselines   --out rerun/external_audit
```

公开副本仅对归档 `protocol.json` 的绝对路径脱敏，并相应更新 `output_manifest.tsv` 中该文件的哈希；其余归档结果文件保持原样。审计会逐项核对公开清单。

## 4. 准备完整输入

按 `data/README.md` 核对来源并取得以下 3 个文件：

```text
frozen_inputs/feasibility_v7/inputs/counts.mtx
frozen_inputs/feasibility_v7/inputs/gene_metadata.tsv
frozen_inputs/feasibility_v7/inputs/cell_metadata.tsv
```

这些文件被 `.gitignore` 排除，不应提交到 GitHub。其余 13 份小型输入已经在 `frozen_inputs/` 中，哈希见 `provenance/inputs.tsv`。

## 5. 主分析与外部分析依赖链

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

## 6. 共同背景外部比较

准备第 4 节的大型输入并完成第 5 节主分析后：

```bash
python -B scripts/external_baselines/test_external_baselines.py
python -B scripts/external_baselines/run_external_baselines.py   --v7-root "$V7"   --out rerun/external_baselines/results_01
```

该脚本固定使用 2,000 次置换和种子 20261201，并核对核心输入及科学核心哈希。输出应再交由 `audit_external_results.py` 独立复核。绘图入口为 `render_external_comparison.py`，精确参数可用 `--help` 查看。

## 7. 固定身份标志与门槛核查

完成主分析和连续身份分析后：

```bash
python -B scripts/identity_check/run_identity_check.py   --project-root .   --input-dir "$V7/inputs"   --v7-results "$V7/results/state_01"   --v8-results "$V8/results/state_01"   --protocol scripts/identity_check/protocol.json   --output-dir rerun/identity_check/results

python -B scripts/identity_check/render_identity_figure.py --directory rerun/identity_check
```

这一步需要大型计数矩阵。本仓库整理时只保留原执行结果和历史验证，没有声称重新执行该分析。

## 8. 从供者 RDS/QC 开始

`export_uniform_identity.R` 读取原项目的 `execution_v2/data/figshare_19243722/rds/` 和 `execution_v2/single_cell/per_donor/`。恢复该布局后：

```bash
Rscript scripts/export_uniform_identity.R "$SOURCE" rerun/identity_export
```

`validate_export.R` 是原导出核查脚本。源 RDS、全细胞 QC 和源数据下载缓存不在本仓库中；只提供公开处理后计数压缩包并不等于已经恢复上述 R 输入布局。

## 9. 预处理与归档脚本

- `prepare_direction_matrices.py`、`prepare_compound_matrices.py` 是真实预处理代码，但按原目录读取 `source_cache` 或源工作簿。原始缓存未打包，需在独立工作目录按脚本顶部路径定义恢复输入。
- `freeze_candidates.py`、`compile_application_evidence.py` 保留原项目相对路径，用于追踪候选及药理证据编译。运行前须按脚本和 `provenance/original_source_file_index.tsv` 恢复原布局。
- 为避免改变科学习惯或静默修改输入，本次没有把这些脚本改写成看似方便、实则未经验证的新接口。
- `results/audits/` 是历史记录；`validation/current_run/` 才是当前整理时的实际执行输出。
