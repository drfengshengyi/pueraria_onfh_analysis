# 成分响应元数据版本差异

历史 `protocols/compound_response_protocol.json` 记录：

- 元数据大小：1,441 字节；
- SHA-256：`ea6e4ec0957f138bdac355b38819e0e5fbfd52dcbf50bdc51044f89292f063f3`。

冻结评分输入 `frozen_inputs/application_v8/inputs/GSE226627_response_metadata.tsv` 与首版 S6g 记录：

- 元数据大小：1,553 字节；
- SHA-256：`732b3bcad77ed0fd984188a29ac32013e7b1e64d39b275be02973d8a2d17e70b`。

v24 的 [S6g](../results/tables/S6g_direct_compound_metadata.tsv) 补充实验条件、过滤规则和用途说明，大小为 1,710 字节，SHA-256 为 `3ff2bc053507121d9420ce79694bafef1c7b615b74f0e9ec59c0a79dad957ac7`。

原协议和冻结输入的响应矩阵 SHA-256 均为 `9ceb0f03e7ba5b01b9eeb93283284e02670573f6b7ce26aee468d274ed567bf7`。`score_direct_compound_responses.py` 记录元数据的路径、大小和哈希，数值评分只读取表达矩阵及权重等输入。S6e、S6f 由原始冻结输入复算。
