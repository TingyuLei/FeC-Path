# Example trajectory (format demonstration only)

`raw_xyz/111/rep01.xyz` is a **100-frame excerpt** taken from the middle of one production trajectory (frames 4950-5049 of 10001):

- surface: Fe(111), replicate 01
- 2115 atoms per frame, 100 frames, about 35 MB
- source: the 6 ps production run used in the accompanying paper

It is included so that a new user can inspect the expected XYZ layout and test file-level parsing without downloading the full 121 GB dataset.

## Important limitation

This excerpt is **not** a scientifically valid input for the full workflow. The production analysis uses 30 trajectories (5 surfaces x 6 replicates, about 28.7 million frames). This file contains only frames 4950-5049 of one replicate: it is far too short for event detection, calibration, or statistics.

`fecpath init` always builds the fixed 30-case project. If you point it at this directory, 29 cases will be reported as unresolved. That is expected and does not indicate a problem with the file.

## What you can do with it

- Inspect the XYZ header and the per-atom columns (`species`, `pos`, `momenta`, `forces`).
- Confirm that your parser handles the long comment line (`Lattice`, `Properties`, `occupancy` JSON, `energy`, `pbc`).
- Use it as a template when preparing your own `repeat-fin/<surface>/repNN.xyz` tree.
- Run `fecpath analyze examples/raw_xyz --output demo_results` for a one-command partial demo (`DEMO_REPORT.json`, per-case tables). It is marked `scientific_release: false`.
- Run `fecpath self-test`, which is independent of this file.

## What this excerpt does not reproduce

- **Time axis.** The XYZ comment carries no absolute time, so `fecpath` falls back to 0.01 ps per frame and starts at 0. The same frames in the production run are 49.5-50.49 ps. Treat the time axis as relative to the excerpt, not as the original trajectory time.
- **Depth layers.** `fecpath` derives the top Fe layer from the first frame of the input. In a mid-trajectory excerpt the surface is already reconstructed, so the heuristic selects a different reference set (1573 Fe atoms here versus 121 at frame 0 of the full run). `depth_layers` and `surface_z_A` therefore do not match the production descriptor; distances, neighbor IDs, and geometry scores do match.

## Packaged demo output

`demo_output/` contains the result of:

```bash
./fecpath analyze examples/raw_xyz --output examples/demo_output
```

- `results/CASE_SUMMARY.csv`: one case, 100 frames, 2115 atoms, 1694 Fe, 421 C; depth p50 -0.549 Å, nearest Fe-C p50 1.912 Å.
- `results/CARBON_FRAME_TABLE.csv`: 42,100 rows (100 frames x 421 C), no NaN/Inf.
- `01_demo_descriptors/Fe111__rep01.h5`: per-frame descriptor store.
- `DEMO_REPORT.json` and `STATUS.json`: explicitly mark `mode=partial_demo`, `scientific_release=false`.

Path fields inside `DEMO_REPORT.json` are relative to `output_root`; the same files in this repository are under `examples/demo_output/`. The demo is tabular only and does not generate publication figures; it is a format and workflow check, not a scientific release.

## Original 30-case reference figures

`reference_figures/` is a copy of the original `figures/` directory from the full 30-case `FEC270_FINAL_20260914` run:

- `main/`: six main figures (`MainFig1`–`MainFig6`);
- `diagnostic_baseline/`: six baseline figures;
- `diagnostic_mechanism/`: eight mechanism diagnostics;
- `source_tables/`, `figure_manifests/`, `FIGURE_INDEX.csv`, `CAPTIONS.md`, and `plotting_scripts/`.

These PNGs are the original production figures, not outputs of the 100-frame demo. They are included as a static visual and data reference. Demo tables and these figures must not be compared point-by-point: the figures use 30 trajectories, the production fixed reference, calibrated O/TP taxonomy, and event statistics, while the demo uses one 100-frame excerpt and descriptive per-case tables. See `reference_figures/COMPARISON.md` for the figure-by-figure mapping. The original plotting code remains in `src/fecpath/reporting/main_figures.py`, `figures.py`, and `baseline_figures.py`, and is used by the full workflow.

## Full dataset

Production trajectories are not distributed in this repository. See the paper's data-availability statement for the archived dataset.

## 中文说明

`raw_xyz/111/rep01.xyz` 是生产轨迹的 **中段 100 帧切片**（第 4950–5049 帧，全长 10001 帧；Fe(111)，rep01，每帧 2115 原子，约 35 MB），仅用于演示 XYZ 格式和文件级解析，**不能**用于事件识别、校准或统计复现。完整分析需要 30 条轨迹（5 晶面 × 6 重复）。用本目录跑 `init` 会提示 29 条未解析，这是预期行为。

切片本身还有两点不代表生产结果：

- **时间轴**：comment 里没有绝对时间，代码按默认 0.01 ps/帧从 0 开始，因此显示 0–0.99 ps；同样这些帧在生产运行中对应 49.5–50.49 ps。
- **depth_layers**：代码用输入的第一帧重新判定顶层 Fe。中段切片的表面已经重构，启发式会选中 1573 个 Fe（生产第 0 帧只选 121 个），所以 `depth_layers` / `surface_z_A` 与生产描述符不一致；距离、邻居 ID 和几何分数则完全一致。

## 中文说明：随包示例结果

`demo_output/` 是用 `./fecpath analyze examples/raw_xyz --output examples/demo_output` 生成的结果，包含 1 条 case、100 帧、每帧 2115 原子（1694 Fe + 421 C）、逐帧 descriptor 和 42,100 行的碳帧表（`results/CARBON_FRAME_TABLE.csv`）。`STATUS.json` 明确标记 `mode=partial_demo`、`scientific_release=false`，不能当作 30 条生产数据的科学发布。demo 只输出表格，不生成论文图。

`DEMO_REPORT.json` 中的路径相对于 `output_root`；仓库内对应文件位于 `examples/demo_output/`。

## 中文说明：原版 30 条静态参考图

`reference_figures/` 是完整 30 条 `FEC270_FINAL_20260914` 运行中 `figures/` 目录的拷贝，包含 6 张主图、6 张 baseline 诊断图、8 张 mechanism 诊断图，以及 `source_tables/`、`figure_manifests/`、`FIGURE_INDEX.csv`、`CAPTIONS.md` 和 `plotting_scripts/`。这些是原版生产图，不是 100 帧 demo 的输出，仅作静态对照；逐图对应关系见 `reference_figures/COMPARISON.md`。demo 表格与原版图不能逐点比较：原版用 30 条轨迹、生产固定参考、校准后的 O/TP 分类和事件统计，demo 只有一条 100 帧切片和描述性表格。原版绘图程序仍是 `src/fecpath/reporting/main_figures.py`、`figures.py`、`baseline_figures.py`，由完整流程调用。

## 中文说明：2026-11-18 论文图源数据

`manuscript_2026-11-18_source_data/` 是按 2026-11-18 最新稿 Figure 1–9 重组的图源数据目录。`FIGURE_SOURCE_MAP.csv` 逐面板列出软件源表、外部数据和“无数值表”三种情况；`PAPER_CONSISTENCY_AUDIT.md` 给出正文数值与软件表的逐项核对，并明确列出仍需作者修改的图注/正文口径。该目录不替代 `reference_figures/`：后者是 2026-09-15 的旧版 6 主图参考，前者才是 2026-11-18 最新稿的图源表。
