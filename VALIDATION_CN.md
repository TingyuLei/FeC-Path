# FeC-Path 1.0.0 验证记录

## 1. 版本与范围

本记录对应公开发布版 **FeC-Path 1.0.0**（Apache-2.0，仅通过 Gitee 发布）。软件用于 Fe–C 分子动力学 XYZ 轨迹的通用后处理与分析；随包校准与验证数据来自 GS-NMD 轨迹。

## 2. 本地验证

已执行并通过：

- Python 语法编译；
- `./fecpath self-test`；
- identity semantics；
- shape/macroepisode contract；
- GS-NMD phase policy；
- numerical core smoke；
- frozen scientific reference；
- complete reporting；
- atomic publication；
- paper staging publish；
- clean runtime source；
- 6 张主图 + 6 张 baseline 诊断图 + 8 张 mechanism 诊断图的生成检查；
- 主图从导出 source data 重绘：6/6；
- 诊断图从导出 source data 重绘：14/14。

## 3. 30 条生产轨迹的全流程验证

对 30 条生产 XYZ 轨迹（5 个晶面 × 6 个重复，100 ps，800 K，0.5 fs，10,001 帧/条，总计 121.4 GB）执行完整 `analyze` 流程：

- 30/30 个 case 完成；
- 14/14 个 stage 为 `true`；
- `software_status=PASS`；
- `release_ready=true`；
- 46/46 项 frozen scientific reference audit 检查通过；
- 六类 case 计数均为 30（registered coordinate、kinetics、sidecar、endpoint graph、endpoint population、event）；
- 关键科学计数与生产参考逐项相同：all-depth events 5,080、direct O→O 857、robust subsurface gateway 1,007、`static_structure_is_dynamic_gateway_event=false`；
- 全流程耗时 76 分 29 秒，输出约 15 GB，日志无 ERROR/Traceback；
- 独立执行 `python3 -m fecpath.cli audit <output>` 仍为 `pass=true`。

## 4. 示例轨迹

`examples/raw_xyz/111/rep01.xyz` 为 Fe(111) rep01 的中段 100 帧片段。执行：

```bash
./fecpath analyze examples/raw_xyz --output examples/demo_output
```

结果：

- 1 条 case、100 帧、每帧 2,115 原子（1,694 Fe + 421 C）；
- `CARBON_FRAME_TABLE.csv` 共 42,100 行，每帧 421 个 C，无 NaN/Inf；
- `CASE_SUMMARY.csv`：depth p05/p50/p95 = -1.773 / -0.549 / 3.462 Å；最近 Fe–C 距离 p50 = 1.912 Å；geometry signed p50 = 0.253；
- demo 只输出 `CASE_SUMMARY.csv`、`CARBON_FRAME_TABLE.csv`、逐帧 descriptor、`DEMO_REPORT.json` 和 `STATUS.json`，不生成论文图；
- 30 条生产轨迹的 6 张主图、6 张 baseline 诊断图和 8 张 mechanism 诊断图已在生产验证中生成并做重绘检查（主图 6/6、诊断图 14/14），但不随包分发；完整流程在本地重跑即可重建；
- `STATUS.json` 标记 `mode=partial_demo`、`scientific_release=false`、`release_gate=DEMO_ONLY_NOT_A_SCIENTIFIC_RELEASE`。

该 demo 的深度中位数与同一批帧的生产 descriptor 相差约 0.145 Å，原因是中段切片按首帧重新选取顶层 Fe（1,573 Fe），而生产流程使用固定参考（121 Fe）；距离、邻居和几何分数与生产逐值一致。时间轴为相对切片起点的 0–0.99 ps，不代表生产绝对时间 49.5–50.49 ps。

## 5. 随包内容边界

本软件包只含软件本体，不含论文相关数据：

| 内容 | 是否随包 | 位置 |
|---|---|---|
| 源码、配置、文档、frozen reference | 是 | `src/`、`config/`、`docs/`、`references/frozen/` |
| 100 帧示例轨迹（Fe(111) rep01） | 是 | `examples/raw_xyz/111/rep01.xyz` |
| 单例 demo 输出（表格） | 是 | `examples/demo_output/` |
| 30 条生产轨迹的图与 source tables | 否 | 本地重跑完整流程生成 |
| 2026-11-18 稿件作图源表 | 否 | ScienceDB，见论文 Data Availability |
| 121.4 GB 原始轨迹 | 否 | ScienceDB，见论文 Data Availability |

## 6. 使用边界

- `examples/demo_output/` 仅用于格式和流程演示，不是 scientific release；
- 30 条原始生产轨迹（121.4 GB）不随包分发；
- 独立 DFT、CDD、Bader、COHP 与 XPS 图依赖外部数据，软件不从 MD 轨迹生成这些数据；
- 只有 `STATUS.json` 中 `release_ready=true` 时，输出才可作为正式 scientific release。
