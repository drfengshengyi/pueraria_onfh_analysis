# 环境记录

- `requirements-recorded.txt`：原科学运行保存的核心 Python 版本，不是本次整理时新安装环境的声明。
- `requirements-preprocess.txt`：在原核心依赖上补充原始成分工作簿读取所需 openpyxl；原协议未保存其精确版本。
- `requirements-plotting.txt`：绘图所需 Matplotlib，以及原身份图交付流程使用的 Pillow/PyMuPDF；这些不是核心数值复算的额外前提。
- `python-version.txt`：原科学 Python 版本。
- R 4.6.1、Matrix、jsonlite、digest 等原始记录见 `../protocols/R_sessionInfo.txt`。

当前整理实际运行版本写入 `../validation/repository_validation.json`。跨版本复算应比较数值和键，不要求 gzip 字节或浮点文本格式完全一致。
