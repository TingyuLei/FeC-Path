# FeC-Path 1.0.0：论文术语

## 内部冻结标签与论文术语

内部 `OTHER` 必须保留在 engine/frozen regression 中，不修改既有科学计数。

论文正文、图、图注中不使用 `OTHER` 作为科学名称，也不使用 `Distorted CFe6` 或 `metaprismatic CFe6` 作为总称。

正式总称：

**non-O/TP Fe–C coordination environments**

主要描述性子类：

- `TP_LIKE_Q4__TP_TEMPLATE_RMS_FAIL` → **distorted TP-like Fe–C coordination**
- `Q4_INTERMEDIATE_BAND` → **O–TP intermediate Fe–C coordination**
- 其余 resolved non-O/TP → **other non-ideal Fe–C coordination environments**

这些名称描述局域 Fe–C coordination environment，不声明新的 crystallographic site、单一 metastable state 或 transition state。

`UNRESOLVED` 是独立 policy/quality state，不与 non-O/TP 合并。

## O–TP shape coordinate

`lambda_OTP` 是项目专用 calibrated O/TP template-space coordinate。它不是 SHAPE/CShM 值，也不是 Bailar twist angle；只用于描述 O-like → intermediate → TP-like 的结构位置和 off-path deviation，不参与重新分类。
