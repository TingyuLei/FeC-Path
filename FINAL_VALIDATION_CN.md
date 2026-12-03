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

## 4. 边界说明

本地环境没有再次对约 121 GB 的 30 条 raw production trajectories 用 **这一份 FINAL wrapper/reporting 版本**重跑一遍。该 30-case raw rebuild 已由 byte-identical 的 RC3 raw/core 数值层完成并通过 frozen-reference audit；FINAL 新增的是 temporal audit/reporting/release layer。

因此服务器正式发布时仍应执行 FINAL 自己的完整 release gate：

```bash
./fecpath self-test
./fecpath init PROJECT --trajectory-root RAW_XYZ_ROOT
./fecpath preflight PROJECT
./fecpath run PROJECT --output RESULTS --workers 30
./fecpath status RESULTS
```

只有 `STATUS.json` 中 `release_ready=true` 才可称为本 FINAL 软件产生的正式 scientific release。
