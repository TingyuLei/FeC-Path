# FeC-Path 1.0.0

仓库：<https://gitee.com/TingyuLei/FeC_Path>

> 公开发布 1.0.0 对应内部 FINAL R1（2.7.0-final，2026-09-14）。`core/` 与 `raw/` 数值科学层未改，仅版本标识、发布元数据与文档更新。

FeC-Path 是 Fe–C 渗碳 GS-NMD 轨迹的统一、可复现分析软件。FINAL 版只保留当前科学模型、当前 GS-NMD 时间上下文和一条正式工作流；开发补丁历史不进入 runtime package。

## 一条正式工作流：raw XYZ → validated results → figures → paper package

```bash
./fecpath self-test
./fecpath init PROJECT --trajectory-root RAW_XYZ_ROOT
./fecpath preflight PROJECT
./fecpath run PROJECT --output RESULTS --workers 30
./fecpath status RESULTS
./fecpath pack RESULTS --profile paper
```

Windows PowerShell（`fecpath` 是 bash 启动脚本，Windows 用 `fecpath.cmd` 或模块入口）：

```powershell
.\fecpath.cmd self-test
.\fecpath.cmd init PROJECT --trajectory-root D:\path\to\raw_xyz
.\fecpath.cmd run PROJECT --output RESULTS --workers 8
```

或：

```powershell
$env:PYTHONPATH="$PWD\src"
python -m fecpath.cli self-test
```

## 一键分析：完整或单例

```bash
./fecpath analyze /path/to/raw_xyz --output RESULTS
```

`analyze` 会先数轨迹：

- **30 条完整轨迹** → 走完整科学流程，与 `run` 相同；
- **1–29 条** → 走单例/部分演示：逐条构建描述符，输出 `CASE_SUMMARY.csv`、`CARBON_FRAME_TABLE.csv`、4 张图和 `DEMO_REPORT.json`，并明确标记 `scientific_release: false`。演示不做校准、事件识别、跨样本统计或论文打包。

随包的 1.0.0 版本已在 30 条生产轨迹（5 晶面 × 6 重复，121.4 GB）上完整跑通：30/30 case、14/14 stage、`release_ready=true`，46/46 项 frozen-reference 审计通过，关键科学计数与 2026-09-14 生产运行完全一致。详见 `FINAL_VALIDATION_CN.md`。

Windows：

```powershell
python -m fecpath.cli analyze D:\path\to\raw_xyz --output RESULTS
```

`run --partial` 和 `preflight --partial` 也可在底层命令上单独使用。

`run` 会自动完成：fresh descriptor → registration/depth → endpoint calibration → path reconstruction → endpoint confidence → mechanism → non-O/TP characterization → event context → O–TP shape/macroepisode analysis → GS-NMD phase/persistence audit → 6-ps within-cycle onset audit → frozen scientific-reference audit → public tables → figures → paper package。

中断后恢复：

```bash
./fecpath resume PROJECT --output RESULTS --workers 30
```

已有 validated engine 只重做 reporting / GS-NMD context：

```bash
./fecpath gsnmd-audit RESULTS
./fecpath publish RESULTS
```

## 示例数据

`examples/raw_xyz/111/rep01.xyz` 是一条生产轨迹的中段 100 帧（第 4950–5049 帧，全长 10001 帧；Fe(111) rep01，2115 原子/帧，约 35 MB），仅用于查看 XYZ 格式和测试解析。它远不足以完成事件识别、校准或统计；严格 `init`/`preflight` 仍要求 30 条。想一键跑演示，用 `fecpath analyze examples/raw_xyz --output demo_results`，输出会标记 `scientific_release: false`。详见 `examples/README.md`。

## 适用范围与限制（1.0.0）

- 代码固定为 5 个 bcc Fe 晶面（100/110/111/211/310）× 6 重复，共 30 条轨迹；换金属、换晶面或换重复数需修改 `src/fecpath/project.py` 中的 `SURFACES` / `REPLICATES`，并重新校准端点与阈值层。随包校准参数仅适用于 Fe–C，不可直接迁移。
- 所有时间均为 GS-NMD protocol time，不是实验寿命或无偏速率常数。
- 仓库不含生产轨迹；`examples/` 下附一条中段 100 帧的格式示例（Fe(111) rep01，2115 原子/帧，约 35 MB），仅用于格式与解析演示，不能用于事件识别、校准或统计。
- 仅支持从仓库根运行；1.0.0 不支持 `pip install`。

## 当前科学原则

FeC-Path 严格解耦：

0. GS-NMD scheduler / driving context；
1. local six-Fe-core geometry；
2. rank-gap shell candidate；
3. Fe identity；
4. carbon motion / event existence；
5. endpoint confidence；
6. shell physicality。

内部冻结状态仍为 `O / TP / OTHER / UNRESOLVED`。`OTHER` 仅是计算/回归 machine label。论文与图中使用：

- **non-O/TP Fe–C coordination environments**（总称）
- **distorted TP-like Fe–C coordination**
- **O–TP intermediate Fe–C coordination**
- **other non-ideal Fe–C coordination environments**

不得把 non-O/TP 总体直接命名为新晶格位点、metaprismatic state 或统一 metastable intermediate。

`CN5 / CN6 / CN7` 是 rank-gap shell candidate，不是 Fe identity。CN6 可为 same-core reorientation；CN7 不自动等于新 Fe addition。source-nearest7 只作为 identity context。

## GS-NMD production protocol

本项目采用用户确认的统一 production protocol：6 ps 周期，0–2 ps NMD scheduler window，2–6 ps RMSD-MTD active window；0–1 ps compression，1–2 ps release。对已捕获且位于 pulse active boundary 以下的 subsurface C，0–2 ps 解释为 **nominal/effective relaxation window**。所有时间均为 biased GS-NMD protocol time，不作为实验无偏物理时钟。

FINAL 版会自动生成 phase-persistence 与 within-cycle onset-rate audit。RMSD-only 不等于“不物理”；relaxation-only 也不证明 barrier crossing 无 bias。

## 输出结构

用户主要查看：

- `RESULTS/results/`：发布表格；
- `RESULTS/audit/`：frozen scientific-reference audit；
- `RESULTS/figures/`：publication main figures + diagnostic figures + source-data + manifests；
- `RESULTS/paper_package/`：论文分析包；
- `RESULTS/STATUS.json`：release gate 状态。

大型中间数据放在隐藏 `RESULTS/.engine/`，用于 resume、审计和 full archive，不需要手工编辑。

## 重要原则

- raw trajectory fresh rebuild，不把旧结果目录当输入 source of truth；
- numerical science core 与 reporting 层分离；
- 每张图附 source-data 与 manifest；
- publication tree atomic replacement，避免 NFS 半成品；
- historical gateway diagnostics 不进入 paper-facing taxonomy；
- frozen-reference audit 失败时拒绝 publish；
- 对未覆盖 motion 不强行分配 mechanism。

## 验证状态（2026-12-03）

- `self-test`：Windows 11 / Python 3.13 与 Linux / Python 3.11 均 PASS。
- `preflight`：生产 30 条轨迹（5 晶面 × 6 重复，121.4 GB）PASS。
- frozen scientific-reference `audit`：对已发布的 FINAL R1 engine 表 PASS。

## 作者与贡献

- **雷庭俞（Tingyu Lei）**：软件设计、实现、验证基础设施与发布工程。
- **王珠倩（Zhuqian Wang）**：科学需求、验证设计与文档。
- **温晓东（Xiaodong Wen）**：supervision、经费与科学讨论。
- **刘星辰（Xingchen Liu）**：supervision、经费与科学讨论。
