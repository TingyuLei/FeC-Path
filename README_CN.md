# FeC-Path 1.0.0

仓库：<https://gitee.com/TingyuLei/FeC_Path>

FeC-Path 是 Fe–C 分子动力学轨迹的通用后处理与分析软件，输入为 XYZ 格式。它不绑定某一特定 MD 引擎或采样协议；随包校准参数和验证是在 GS-NMD 轨迹上完成的，但解析与分析层可处理任何符合相同 XYZ 格式、原子顺序一致的轨迹。

## 功能

- 读取带 species、坐标、晶胞、PBC 及可选附加列的 XYZ 帧。
- 计算帧级 Fe–C 描述符，覆盖深度、局域配位、壳层几何、碳运动与端点置信度。
- 基于冻结的科学参考，识别转化事件并汇总统计。
- 生成发表级图件、source data、清单和论文分析包。
- 一条命令入口：`analyze` 在 30 条完整轨迹时走完整流程，在 1–29 条时走描述性演示。

## 运行环境

- Python 3.10+（self-test 已在 Python 3.13 / Windows 11 验证；生产运行在 Linux）
- `numpy`、`pandas`、`scipy`、`matplotlib`、`h5py`

```bash
pip install -r requirements.txt
```

需在仓库根目录运行；`config/` 和 `references/` 按仓库根解析。1.0.0 不支持 editable install。

## 快速开始

Linux / macOS：

```bash
export PYTHONPATH="$PWD/src"
./fecpath self-test
./fecpath init PROJECT --trajectory-root /path/to/raw_xyz
./fecpath preflight PROJECT
./fecpath run PROJECT --output RESULTS --workers 30
./fecpath status RESULTS
./fecpath pack RESULTS --profile paper
```

Windows PowerShell：

```powershell
$env:PYTHONPATH="$PWD\src"
python -m fecpath.cli self-test
python -m fecpath.cli init PROJECT --trajectory-root D:\path\to\raw_xyz
python -m fecpath.cli preflight PROJECT
python -m fecpath.cli run PROJECT --output RESULTS --workers 8
```

也可使用包装脚本：

```powershell
.\fecpath.cmd self-test
```

## 一键分析

```bash
./fecpath analyze /path/to/raw_xyz --output RESULTS
```

`analyze` 会先数输入轨迹：

- **30 条完整轨迹** → 完整科学流程，与 `run` 相同。
- **1–29 条** → 描述性部分演示：逐条 descriptor、`CASE_SUMMARY.csv`、`CARBON_FRAME_TABLE.csv`、最多 10 张图、`DEMO_FIGURE_INDEX.csv`、`DEMO_REPORT.json` 和 `STATUS.json`。演示明确标记 `scientific_release: false`，不做校准、事件识别、跨样本统计、Fe 邻居身份判定或论文打包。

Windows：

```powershell
python -m fecpath.cli analyze D:\path\to\raw_xyz --output RESULTS
```

`run --partial` 和 `preflight --partial` 也可在底层命令上单独使用。

对 GS-NMD 输入，可选命令可为已有结果补充 protocol phase 上下文；普通 MD 轨迹不需要：

```bash
./fecpath gsnmd-audit RESULTS
```

## 输入结构

`init` 期望每条轨迹位于 `repeat-fin/<surface>/` 下：

```
raw_xyz/
  100/rep01.xyz ... rep06.xyz
  110/rep01.xyz ... rep06.xyz
  111/rep01.xyz ... rep06.xyz
  211/rep01.xyz ... rep06.xyz
  310/rep01.xyz ... rep06.xyz
```

`init` 接受的其它文件名见 `src/fecpath/project.py` 的 `_trajectory_candidates()`。参考碳化物和路径结构会自动复制到项目中。

## 示例数据

`examples/raw_xyz/111/rep01.xyz` 是一条生产轨迹的中段 100 帧（第 4950–5049 帧，全长 10001 帧；Fe(111) rep01，2115 原子/帧，约 35 MB），仅用于查看格式、测试解析和演示。它远不足以完成事件识别、校准或统计；严格 `init`/`preflight` 仍要求 30 条。

```bash
./fecpath analyze examples/raw_xyz --output examples/demo_output
```

随包 `examples/demo_output/` 是上面命令的结果：1 条案例、100 帧、每帧 421 个 C、42,100 行碳帧表，以及 10 张描述性图件，覆盖碳深度、渗入比例、局域几何组成、状态空间、壳层几何、深度景观、垂直运动、结构快照、表面参考和几何–深度映射。详见 `examples/README.md` 的说明与限制。

## 输出结构

- `RESULTS/results/` — 发布表格；
- `RESULTS/audit/` — frozen scientific-reference 审计；
- `RESULTS/figures/` — 主图、诊断图、source-data、图件清单和重绘脚本；
- `RESULTS/paper_package/` — 论文分析包；
- `RESULTS/STATUS.json` — 发布门状态。

大型中间数据位于 `RESULTS/.engine/`，用于续跑和完整归档。

## 适用范围与限制（1.0.0）

- **Fe–C 校准。** 完整流程固定为 5 个 bcc Fe 晶面（100/110/111/211/310）× 6 重复；换金属、晶面或重复数需修改 `src/fecpath/project.py` 的 `SURFACES` / `REPLICATES`，并重新校准端点与阈值层。
- **时间轴。** 若 XYZ comment 带时间则使用该时间，否则按 0.01 ps/帧处理。所有时间均为轨迹/协议时间，不是实验寿命或无偏速率常数。
- **演示不是科学发布。** 1–29 条只生成描述性单案例图件，并明确标记 `scientific_release: false`。
- **不含生产轨迹。** 仓库只包含代码、配置、参考结构、frozen 测试数据以及 `examples/` 下的一条 100 帧格式示例。

## 验证状态

随包 1.0.0 已在 30 条生产轨迹（5 晶面 × 6 重复，121.4 GB）上完整跑通：30/30 case、14/14 stage gate、`release_ready=true`、46/46 项 frozen-reference 审计通过；关键科学计数与 2026-09-14 生产运行完全一致。详见 `FINAL_VALIDATION_CN.md`。

## 引用

见 `CITATION.cff`。归档发布注册 DOI 后会补充。

## 作者与贡献

- **雷庭俞（Tingyu Lei）**：软件设计、实现、验证基础设施与发布工程。
- **王珠倩（Zhuqian Wang）**：论文撰写、科学需求与验证设计。
- **温晓东（Xiaodong Wen）**：supervision、经费与科学讨论。
- **刘星辰（Xingchen Liu）**：supervision、经费与科学讨论。

## 许可

Apache License 2.0，见 `LICENSE`。

## 联系方式

雷庭俞，leitingyu@sxicc.ac.cn
中国科学院山西煤炭化学研究所 煤转化国家重点实验室，太原 030001
