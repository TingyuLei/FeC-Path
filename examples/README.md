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
- Run `fecpath analyze examples/raw_xyz --output demo_results` for a one-command partial demo (`DEMO_REPORT.json`, per-case tables, figures). It is marked `scientific_release: false`.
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
- `01_demo_descriptors/Fe111__rep01.h5`: per-frame descriptor store used to build the figures.
- `DEMO_REPORT.json` and `STATUS.json`: explicitly mark `mode=partial_demo`, `scientific_release=false`.
- `results/DEMO_FIGURE_INDEX.csv` and `figures/CAPTIONS.md`: map each demo figure to its full-workflow analog and list the demo limitation.
- `figures/`: 10 descriptive figure pages — overview, carbon depth/penetration, local coordination landscape, state space, shell geometry, depth landscape, vertical motion, structural snapshots, surface reference, and geometry–depth mapping.

Path fields inside `DEMO_REPORT.json` are relative to `output_root`; the same files in this repository are under `examples/demo_output/`. This demo is a format and workflow check, not a scientific release.

## Full dataset

Production trajectories are not distributed in this repository. See the paper's data-availability statement for the archived dataset.

## 中文说明

`raw_xyz/111/rep01.xyz` 是生产轨迹的 **中段 100 帧切片**（第 4950–5049 帧，全长 10001 帧；Fe(111)，rep01，每帧 2115 原子，约 35 MB），仅用于演示 XYZ 格式和文件级解析，**不能**用于事件识别、校准或统计复现。完整分析需要 30 条轨迹（5 晶面 × 6 重复）。用本目录跑 `init` 会提示 29 条未解析，这是预期行为。

切片本身还有两点不代表生产结果：

- **时间轴**：comment 里没有绝对时间，代码按默认 0.01 ps/帧从 0 开始，因此显示 0–0.99 ps；同样这些帧在生产运行中对应 49.5–50.49 ps。
- **depth_layers**：代码用输入的第一帧重新判定顶层 Fe。中段切片的表面已经重构，启发式会选中 1573 个 Fe（生产第 0 帧只选 121 个），所以 `depth_layers` / `surface_z_A` 与生产描述符不一致；距离、邻居 ID 和几何分数则完全一致。

## 中文说明：随包示例结果

`demo_output/` 是用 `./fecpath analyze examples/raw_xyz --output examples/demo_output` 生成的结果，包含 1 条 case、100 帧、每帧 2115 原子（1694 Fe + 421 C）、10 张描述性图件，以及 42,100 行的碳帧表（`results/CARBON_FRAME_TABLE.csv`）。`STATUS.json` 明确标记 `mode=partial_demo`、`scientific_release=false`，不能当作 30 条生产数据的科学发布。`results/DEMO_FIGURE_INDEX.csv` 与 `figures/CAPTIONS.md` 给出了每张图对应的完整流程图型和演示限制。

`DEMO_REPORT.json` 中的路径相对于 `output_root`；仓库内对应文件位于 `examples/demo_output/`。
