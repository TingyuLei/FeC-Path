# 原版 30 条图件与 100 帧 demo 的对照

这里只做**类型和数据来源的对照**，不表示两者可以逐点比较。原版图来自 30 条生产轨迹；demo 只有 Fe(111) rep01 的第 4950–5049 帧。

| 原版图 | 原版展示内容 | demo 对应数据 | 是否可直接比较 |
|---|---|---|---|
| `main/MainFig1_GSNMD_FeCPath_framework.png` | 采样/分析层级示意图 | 无 | 否，概念图 |
| `main/MainFig2_facet_carburization_accessibility.png` | 5 个晶面的碳渗入曲线和 RMST | `results/CASE_SUMMARY.csv` 的 Fe(111) 深度/渗入比例 | 否，只有 1 个晶面 |
| `main/MainFig3_local_coordination_landscape.png` | 拓扑确认的 O/TP/non-O/TP 组成 | `results/CARBON_FRAME_TABLE.csv` 的 `geometry_signed`、`geometry_margin` | 否，demo 未做拓扑确认分类 |
| `main/MainFig4_migration_network_and_phase_organization.png` | 稳定态事件网络和 phase onset ratio | 无 | 否，demo 不做事件识别 |
| `main/MainFig5_shell_geometry_and_Fe_identity.png` | gateway 几何、CN6/CN7 与 Fe 邻居身份 | `results/CARBON_FRAME_TABLE.csv` 的 Fe–C 距离列 | 否，demo 不做身份判定 |
| `main/MainFig6_structural_progression_and_CN7.png` | O→TP 结构组织、CN7 physicality/persistence | 无 | 否，demo 没有 shape/CN7 表 |

诊断图 `diagnostic_baseline/` 和 `diagnostic_mechanism/` 同样是 30 条全量 engine 的输出；demo 不生成这些诊断量。demo 的用途是检查 XYZ 解析、逐帧 descriptor、深度/距离/几何分数的计算和 CSV 输出，不是复现论文图。

如果你需要和论文图逐点一致的数值，应使用完整 30 条输入执行 `fecpath run`，由 `src/fecpath/reporting/main_figures.py`、`figures.py`、`baseline_figures.py` 重新生成；本目录的 PNG 是那次运行的静态存档。
