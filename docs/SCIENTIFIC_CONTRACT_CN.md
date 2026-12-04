# FeC-Path 1.0.0 科学契约

## 独立观测层

0. **GS-NMD scheduler / driving context**：6 ps production scheduler；0–2 ps NMD nominal/effective relaxation window；2–6 ps RMSD-MTD active exploration。
1. **local six-Fe-core geometry**：内部 `O / TP / OTHER / UNRESOLVED`；paper-facing 分别为 `O-type / TP-type / Non-O/TP type / Other`。
2. **geometric rank-gap shell candidate**：`CN5 / CN6 / CN7 / unresolved`。
3. **Fe identity**：相对于 source six-Fe core 与 source-nearest7 identity context 单独判定。
4. **carbon motion / event existence**：独立于 gateway CN。
5. **endpoint confidence**：O/TP pair endpoints 的独立质量层。
6. **shell physicality**：绝对距离敏感性审计，不设新的硬 chemical cutoff。

任何一层不得替代另一层。

## Fe identity

允许 same-six Fe O↔TP 与 CN6 same-core reorientation。正式 identity families 包括 `SAME_CORE_REORIENTATION`、`FE_LOSS`、`FE_EXCHANGE`、`MULTI_EXCHANGE`、`PREEXISTING_SOURCE_TOP7_NEIGHBOR`、`FE_ADDITION` 及 mixed/complex families。

source-nearest7 只是 identity context，绝不是 chemical CN。CN7 中 pre-existing source-top7 external Fe 与真正 context 外进入的 Fe 必须分开。

## Non-O/TP type

内部 machine label `OTHER` 只为 frozen regression/provenance 保留。paper-facing 类别名是 **Non-O/TP type**。它主要包含 **Distorted TP-like**、**O-TP intermediate** 与少量 **Other non-ideal** resolved environments。不得把整个集合提升成单一新 site 或统一中间态。

内部 `UNRESOLVED` 对应论文类别 **Other**，表示未通过几何筛选的排除类，不是 `Non-O/TP type` 的别名。

## 冻结解释边界

- CN7 在 O↔TP 中常见，但不是必经 gateway。
- CN6 不等于 Fe exchange；same-core reorientation 是主要 CN6 identity 类别。
- O↔TP CN7 主体为 `PREEXISTING_SOURCE_TOP7_NEIGHBOR`，真正 `FE_ADDITION` 很少。
- stable-pair framework 覆盖大多数 subsurface significant motion，但不宣称 100%。
- 未覆盖 motion 不得强行归入现有 mechanism。
- O–TP shape ordering 是统计结构趋势，不是 deterministic reaction coordinate。

## GS-NMD phase-aware interpretation

production protocol：0–1 ps compression，1–2 ps release，2–6 ps RMSD-MTD active，6 ps 周期重复。对已捕获 subsurface C，0–2 ps 作为 nominal/effective relaxation window。

phase audit 和 within-cycle onset audit 只增加 temporal context，不重新计算 geometry、CN、Fe identity 或 event existence。

- `RMSD_ONLY`：active window 中访问；不自动判定为 artefact。
- `RMSD_INITIATED_RELAXATION_PERSISTENT`：active window 启动并延续到 subsequent relaxation，是更强 persistence 证据。
- `RELAXATION_ONLY`：不能证明 crossing 无 bias；前一个 active window 可能已预组织体系。
- within-cycle onset-rate ratio 必须按 subsurface-carbon protocol-time exposure 归一化。
- protocol-time frequency / residence / branching 不是 equilibrium probability 或真实 rate constant。
