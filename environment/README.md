# 运行环境

复算 v24 的 15 张表只需 Python 和 NumPy。本次使用 Python 3.14.6、NumPy 2.5.1，安装清单见 [requirements-v24.txt](requirements-v24.txt)。另运行 `validation/run_bounded_checks.py` 时还需要 pandas，本次使用 3.0.5。具体命令见 [REPRODUCE.md](../REPRODUCE.md)。

原始分析使用独立的 Python 3.10.12 环境。两套依赖各自固定了 NumPy 版本，请分开安装。

- [requirements-recorded.txt](requirements-recorded.txt) 列出原始核心科学计算依赖。threadpoolctl 版本未记录。
- [requirements-preprocess.txt](requirements-preprocess.txt) 补充读取原始成分工作簿的 openpyxl。
- [requirements-plotting.txt](requirements-plotting.txt) 列出绘图和图件导出依赖。
- [python-version.txt](python-version.txt) 和 [R_sessionInfo.txt](../protocols/R_sessionInfo.txt) 保留原分析的环境信息。
