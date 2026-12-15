# 运行环境

复算 v27 的 30 张结果表使用 Python 3.14.6 和 NumPy 2.5.1，见 [requirements-v27.txt](requirements-v27.txt)。静态校验及 GO 主分析仅需 Python 标准库。可选脚本 `reproduce/GO_BP/src/verify.py` 使用独立的 Python 3.12.16、NumPy 2.4.6 和 SciPy 1.18.0 环境，详见[统计核对记录](../reproduce/GO_BP/QA_statistics.txt)。原环境的 [v24 依赖](requirements-v24.txt) 继续保留。

运行 `validation/run_bounded_checks.py` 另需 pandas，历史核对环境使用 3.0.5。具体命令见 [REPRODUCE.md](../REPRODUCE.md)。

原始分析使用独立的 Python 3.10.12 环境。两套依赖各自固定了 NumPy 版本，请分开安装。

- [requirements-recorded.txt](requirements-recorded.txt) 列出原始核心科学计算依赖。threadpoolctl 版本未记录。
- [requirements-preprocess.txt](requirements-preprocess.txt) 补充读取原始成分工作簿的 openpyxl。
- [requirements-plotting.txt](requirements-plotting.txt) 列出绘图和图件导出依赖。
- [python-version.txt](python-version.txt) 和 [R_sessionInfo.txt](../protocols/R_sessionInfo.txt) 保留原分析的环境信息。
