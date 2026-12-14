# 成分响应元数据版本差异

历史 `protocols/compound_response_protocol.json` 记录：

- 元数据大小：1,441 字节；
- SHA-256：`ea6e4ec0957f138bdac355b38819e0e5fbfd52dcbf50bdc51044f89292f063f3`。

当前 `frozen_inputs/application_v8/inputs/GSE226627_response_metadata.tsv` 与表 S6g 记录：

- 元数据大小：1,553 字节；
- SHA-256：`732b3bcad77ed0fd984188a29ac32013e7b1e64d39b275be02973d8a2d17e70b`。

两者的响应矩阵 SHA-256 均为 `9ceb0f03e7ba5b01b9eeb93283284e02670573f6b7ce26aee468d274ed567bf7`，冻结权重和候选表哈希也一致。`score_direct_compound_responses.py` 对元数据记录路径、大小和哈希，但不读取其列参与数值评分。因此本次复算比较响应数值、基因贡献和键，不把新旧元数据说成同一版本，也不要求新输出协议与历史协议逐字节相同。
