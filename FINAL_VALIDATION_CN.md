# FeC-Path 1.0.0 validation record（内部 FINAL R1 谱系）

> **R1 distribution hotfix（2026-09-14）**  
> R1 只修复 `gsnmd_within_cycle_audit` 的 release-gate reducer。原 FINAL 把
> 预期为 `false` 的 provenance 字段 `raw_md_rerun` 与必须为 `true` 的科学
> 不变量一起传入 `all(invariants.values())`，因此会在科学输出正确时仍得到
> `pass=false`。R1 改为显式验证五个正向不变量为 `true`，同时要求
> `raw_md_rerun=false`。未修改 `core/`、`raw/`、分类器、阈值、frozen
> reference 或任何科学计数，并新增了针对这一失效模式的 self-test 回归测试。

## 1. 数值科学核心

本 FINAL 包的 `src/fecpath/core/*.py` 与 `src/fecpath/raw/*.py` 已和下列经过 30 条 raw XYZ end-to-end/frozen-reference 验证的 RC3 clean 包逐文件 SHA256 比较：

- `FeC-Path_V2.7.0_RC3_CLEAN_20260911.zip`
- SHA256 `388fd8025d1120b738aef6ca96a8df4cd0f323a3021854df9c93427e85917369`

比较结果：

- `src/fecpath/core`: **19/19 Python files byte-identical**；
- `src/fecpath/raw`: **8/8 Python files byte-identical**。

因此 FINAL 没有重新定义已经验证的 raw/数值 science core。

## 2. FINAL 新增层

FINAL 在冻结 science core 之上增加/整理：

- GS-NMD 6 ps scheduler phase/persistence audit；
- exposure-normalized within-cycle onset audit；
- publication-facing non-O/TP Fe–C coordination terminology；
- clean public results tree；
- 6 张 trajectory-derived main paper figures；
- baseline/mechanism diagnostic figures；
- per-figure source-data、manifest 与 replot scripts；
- atomic publication、resume/release gate 与 paper package。

独立 DFT/charge/COHP 图依赖外部 DFT 原始数据，软件不会从 MD 轨迹伪造这些数据，因此不作为 trajectory-only 自动图的一部分。

## 3. 本 FINAL 包本地验证

已执行：

- Python syntax compilation：PASS；
- `./fecpath self-test`：PASS；
- identity semantics：PASS；
- shape/macroepisode contract：PASS；
- GS-NMD phase policy：PASS；
- numerical core smoke：PASS；
- frozen scientific reference：PASS；
- complete reporting：PASS；
- atomic publication：PASS；
- paper staging publish：PASS；
- clean runtime source：PASS；
- 6 main + 6 baseline diagnostic + 8 mechanism diagnostic figure generation smoke test：PASS；
- main figure replot from exported source-data：6/6 PASS；
- diagnostic figure replot from exported source-data：14/14 PASS。

## 4. 30 条完整轨迹的 1.0.0 全流程验证（2026-12-03/04）

2026-12-03 22:52 至 2026-12-04 00:08，在 gpunode12 上用 1.0.0 的 `analyze` 对生产输入 `repeat-fin` 的 30 条 raw XYZ（5 晶面 × 6 重复，121.4 GB）执行了完整流程。本次运行从原始 XYZ 重新构建 descriptor、注册坐标 sidecar、Q4 拓扑 sidecar 和事件核心，未复用任何旧 descriptor 或旧 event core：

```bash
python3 -m fecpath.cli analyze /export/home/leitingyu/MDtraj_Analysis/CN7_FINAL_RERUN/repeat-fin \
  --output /export/home/leitingyu/MDtraj_Analysis/CN7_FINAL_RERUN/FeC_Path_full_verify_20261203_225159 \
  --workers 30
```

验证结果：

- 30/30 个 case 完成；14/14 个 stage 为 `true`；
- `software_status=PASS`；
- `release_ready=true`，`scientific_status=FINAL_SCIENTIFIC_RELEASE_READY`；
- 46/46 项 frozen scientific reference audit 检查通过；
- 六类 case 计数均为 30（registered coordinate、kinetics、sidecar、endpoint graph、endpoint population、event）；
- 关键科学计数与 2026-09-14 生产运行逐项相同：all-depth events 5080、direct O→O 857、robust subsurface gateway 1007、`static_structure_is_dynamic_gateway_event=false`；
- 全流程耗时 76 分 29 秒，输出约 15 GB，日志无 ERROR/Traceback；
- 独立执行 `python3 -m fecpath.cli audit <output>` 仍为 `pass=true`。

因此 `FINAL_BUILD_INFO.json` 中 `exact_final_raw_30_local_rerun` 已更新为 `true`。

## 5. 示例轨迹的 partial demo 验证

`examples/raw_xyz/111/rep01.xyz`（中段 100 帧）执行：

```bash
./fecpath analyze examples/raw_xyz --output examples/demo_output
```

验证结果：

- 识别 1 条 case、100 帧、每帧 2115 原子（1694 Fe + 421 C）；`CARBON_FRAME_TABLE.csv` 共 42,100 行，每帧 421 个 C，无 NaN/Inf；
- `CASE_SUMMARY.csv`：depth p05/p50/p95 = -1.773 / -0.549 / 3.462 Å；最近 Fe–C 距离 p50 = 1.912 Å；geometry signed p50 = 0.253；
- demo 只输出 `CASE_SUMMARY.csv`、`CARBON_FRAME_TABLE.csv`、逐帧 descriptor、`DEMO_REPORT.json` 和 `STATUS.json`，不生成论文图；
- 原版 30 条运行的 6 张主图、6 张 baseline 诊断图和 8 张 mechanism 诊断图已作为静态参考图收入 `examples/reference_figures/`，不会与 100 帧 demo 逐点比较；
- `STATUS.json` 标记 `mode=partial_demo`、`scientific_release=false`、`release_gate=DEMO_ONLY_NOT_A_SCIENTIFIC_RELEASE`。

该 demo 的深度中位数与同一批帧的生产 descriptor 相差约 0.145 Å，原因是中段切片按首帧重新选取顶层 Fe（1573 Fe）而不是生产固定参考（121 Fe）；距离、邻居和几何分数与生产逐值一致。时间轴也是相对切片起点 0–0.99 ps，不代表生产绝对时间 49.5–50.49 ps。示例输出放在 `examples/demo_output/`，仅供格式和流程演示。

## 6. 边界说明

30 条 raw production trajectories 已用 **这一份 1.0.0 wrapper/reporting 版本**完成全流程重跑并通过 frozen-reference audit；FINAL 新增的 temporal audit/reporting/release layer 与冻结 science core 均已在本次运行中执行。

服务器正式发布时仍应执行完整 release gate：

```bash
./fecpath self-test
./fecpath init PROJECT --trajectory-root RAW_XYZ_ROOT
./fecpath preflight PROJECT
./fecpath run PROJECT --output RESULTS --workers 30
./fecpath status RESULTS
```

只有 `STATUS.json` 中 `release_ready=true` 才可称为本 FINAL 软件产生的正式 scientific release。
