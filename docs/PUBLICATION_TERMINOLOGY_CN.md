# FeC-Path 1.0.0：论文术语映射

## 1. 类别名：软件内部标签与论文用词

软件内部继续保留冻结标签，以保证 frozen regression 和既有计数不变；对外输出统一使用论文 Figure 4c 的类别名：

| 软件内部标签 | 论文/公开输出名 | 含义 |
|---|---|---|
| `O` | `O-type` | 通过 O 模板确认的八面体端点 |
| `TP` | `TP-type` | 通过 TP 模板确认的三棱柱端点 |
| `OTHER` | `Non-O/TP type` | 通过几何筛选、但未通过 O/TP 拓扑模板确认的六配位构型 |
| `UNRESOLVED` | `Other` | 未通过几何筛选的排除类（CN < 6、d6 > 3.2 Å 或技术性失败） |

**关键区别：** 论文里的类别 `Other` 对应软件的 `UNRESOLVED`，不是软件的 `OTHER`。软件的 `OTHER` 对应论文的 `Non-O/TP type`。这两个名字不能互换。

## 2. `Non-O/TP type` 的内部组成

论文 Figure 4c 对 `Non-O/TP type` 给出三个描述性子类，软件公开输出使用同名标签：

- `TP_LIKE_Q4__TP_TEMPLATE_RMS_FAIL` → `Distorted TP-like`
- `Q4_INTERMEDIATE_BAND` → `O-TP intermediate`
- 其余 resolved non-O/TP → `Other non-ideal`

这里的 `Other non-ideal` 是 `Non-O/TP type` 内部的一个子类，不是上面的类别 `Other`。两者含义不同，图和表中不要混用。

这些名称描述局域 Fe–C coordination environment，不声明新的 crystallographic site、单一 metastable state 或 transition state。

## 3. O–TP shape coordinate

`lambda_OTP` 是项目专用 calibrated O/TP template-space coordinate。它不是 SHAPE/CShM 值，也不是 Bailar twist angle；只用于描述 O-like → intermediate → TP-like 的结构位置和 off-path deviation，不参与重新分类。
