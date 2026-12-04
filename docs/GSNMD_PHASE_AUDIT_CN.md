# GS-NMD phase / within-cycle audit

FINAL 版使用用户确认的统一 production scheduler：

- 6 ps cycle；
- 0–1 ps NMD compression；
- 1–2 ps NMD release；
- 2–6 ps RMSD-MTD active exploration。

对已经被捕获且位于 pulse active boundary 以下的 subsurface C，0–2 ps 作为 nominal/effective relaxation window。该术语不表示体系整体处于无偏平衡。

`gsnmd-audit` 只增加时间上下文，不重新计算 O/TP/internal OTHER、CN5/6/7、Fe identity 或 event existence。

主要输出：

- `gsnmd_phase_audit/NON_OTP_RELAXATION_PERSISTENCE.csv.gz`
- `gsnmd_phase_audit/NON_OTP_RELAXATION_SUMMARY.csv`
- `gsnmd_phase_audit/CN7_RELAXATION_PERSISTENCE.csv.gz`
- `gsnmd_phase_audit/EVENT_GSNMD_PHASE_CONTEXT.csv.gz`
- `gsnmd_phase_audit/MOTION_GSNMD_PHASE_CONTEXT.csv.gz`
- `gsnmd_within_cycle_audit/WITHIN_CYCLE_PHASE_RATE_SUMMARY.csv`
- `gsnmd_within_cycle_audit/WITHIN_CYCLE_ONSET_HISTOGRAM_0p25ps.csv`
- `gsnmd_within_cycle_audit/OTP_GATEWAY_PHASE_RATE_SUMMARY.csv`
- `gsnmd_within_cycle_audit/OTP_GATEWAY_WITHIN_CYCLE_ONSETS.csv.gz`

within-cycle onset rate 使用 subsurface-carbon protocol-time exposure 归一化。
