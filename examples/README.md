# Example trajectory (format demonstration only)

`raw_xyz/111/rep01.xyz` is a **100-frame excerpt** taken from the middle of one production trajectory (frames 4950-5049 of 10001):

- surface: Fe(111), replicate 01
- 2115 atoms per frame, 100 frames, about 35 MB
- source: the 6 ps GS-NMD production run used in the accompanying paper

It is included so that a new user can inspect the expected XYZ layout and test file-level parsing without downloading the full 121 GB dataset.

## Important limitation

This excerpt is **not** a scientifically valid input for the full workflow. The production analysis uses 30 trajectories (5 surfaces x 6 replicates, about 28.7 million frames). This file contains only frames 4950-5049 of one replicate: it is far too short for event detection, calibration, or statistics.

`fecpath init` always builds the fixed 30-case project. If you point it at this directory, 29 cases will be reported as unresolved. That is expected and does not indicate a problem with the file.

## What you can do with it

- Inspect the XYZ header and the per-atom columns (`species`, `pos`, `momenta`, `forces`).
- Confirm that your parser handles the long comment line (`Lattice`, `Properties`, `occupancy` JSON, `energy`, `pbc`).
- Use it as a template when preparing your own `repeat-fin/<surface>/repNN.xyz` tree.
- Run `fecpath self-test`, which is independent of this file.

## Full dataset

Production trajectories are not distributed in this repository. See the paper's data-availability statement for the archived dataset.

## 中文说明

`raw_xyz/111/rep01.xyz` 是生产轨迹的 **中段 100 帧切片**（第 4950–5049 帧，全长 10001 帧；Fe(111)，rep01，每帧 2115 原子，约 35 MB），仅用于演示 XYZ 格式和文件级解析，**不能**用于事件识别、校准或统计复现。完整分析需要 30 条轨迹（5 晶面 × 6 重复）。用本目录跑 `init` 会提示 29 条未解析，这是预期行为。
