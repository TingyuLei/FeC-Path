# FeC-Path 1.0.0 软件结构

正式包只有一个 Python package `src/fecpath/` 和一个公共入口 `./fecpath`。

- `raw/`：raw XYZ、PBC、descriptor、registration；
- `core/`：经过 frozen regression 保护的数值科学核心；
- `analysis/`：non-O/TP、event context、shape/macroepisode、GS-NMD phase 与 within-cycle audit；
- `reporting/`：public tables、main figures、diagnostic figures、paper package；
- `audit.py`：frozen scientific-reference regression；
- `workflow.py`：stage validation、resume、atomic publish、pack。

`.engine/` 是内部可审计 workspace；`results/`、`figures/`、`paper_package/` 是 clean publication-facing outputs。

FINAL 包不携带开发 patch 历史。
