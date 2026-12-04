# Original 30-case reference figures

This directory is a copy of the `figures/` directory from the full 30-case production run:

`FEC270_FINAL_20260914/figures/`

It contains:

- `main/` — six original main figures (`MainFig1`–`MainFig6`);
- `diagnostic_baseline/` — six baseline figures;
- `diagnostic_mechanism/` — eight mechanism diagnostic figures;
- `source_tables/`, `figure_manifests/`, `FIGURE_INDEX.csv`, `CAPTIONS.md`, and `plotting_scripts/`.

The PNGs are the original production figures. They are **not** outputs of the 100-frame demo in `../demo_output/`. They are included as a static visual and data reference for comparison.

Do not compare the demo tables with these figures point-by-point. The figures use all 30 trajectories, the production fixed reference, topology-confirmed O/TP/non-O/TP taxonomy, and event statistics. The demo uses one 100-frame mid-trajectory excerpt and descriptive per-case tables. Counts, depth references, classification labels, and time axes are therefore different by design.

The original plotting code is part of the repository:

- `src/fecpath/reporting/main_figures.py` — main figures;
- `src/fecpath/reporting/figures.py` — mechanism diagnostics;
- `src/fecpath/reporting/baseline_figures.py` — baseline diagnostics;
- `src/fecpath/reporting/complete_figures.py` — full figure set.

These functions are used by the complete 30-case workflow. The partial demo is data-only and does not call them, because the original figure functions require the full engine tables, not a single 100-frame excerpt.

## 中文说明

本目录是完整 30 条生产运行 `FEC270_FINAL_20260914/figures/` 的拷贝，包含 6 张主图、6 张 baseline 诊断图、8 张 mechanism 诊断图，以及原始 source tables、图件清单、图注和重绘脚本。

这些 PNG 是原版生产图，不是 `../demo_output/` 中 100 帧 demo 的输出。它们只作为静态对照，不能与 demo 表格逐点比较：原版使用 30 条轨迹、生产固定参考、拓扑确认的 O/TP/non-O/TP 分类和事件统计；demo 只有一条 100 帧切片和描述性表格，因此计数、深度参考、分类标签和时间轴都不同。

原版绘图程序位于 `src/fecpath/reporting/`，由完整 30 条流程调用。部分 demo 只输出数据，不调用这些绘图函数，因为原版函数依赖完整 engine 表，不能直接使用单条 100 帧切片。
