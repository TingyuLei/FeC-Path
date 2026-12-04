# Manuscript consistency audit (2026-11-18)

Source manuscript: `修改-2026.11.18-lty.docx`
Source SI: `SI-修改2026.11.18-lty.docx`

The audit separates three questions:

1. Does the value in the manuscript text match a software table?
2. Does the plotted figure panel match that same table?
3. Is the table itself sufficient to reproduce the plotted quantity?

A value can pass (1) and fail (3). Those cases are listed separately.

## Class-name mapping

| Software internal label | Manuscript / public label |
|---|---|
| `O` | `O-type` |
| `TP` | `TP-type` |
| `OTHER` | `Non-O/TP type` |
| `UNRESOLVED` | `Other` |

The manuscript's class `Other` is the geometric-screening exclusion class, corresponding to software `UNRESOLVED`; it is not software `OTHER`. Software `OTHER` corresponds to the manuscript's `Non-O/TP type`. The subtype `Other non-ideal` is inside `Non-O/TP type` and is distinct from the class `Other`.

## Values that match the software tables

| Manuscript value | Source table | Result |
|---|---|---|
| 28,685,512 subsurface carbon frames | `fig4/fig4c_state_population.csv` sum | pass |
| O / TP / non-O/TP / unresolved = 17.97 / 2.28 / 38.88 / 40.87% | `fig4/fig4c_state_population.csv` | pass (17.975 / 2.276 / 38.880 / 40.869%) |
| non-O/TP = 74.23 / 21.46 / 4.31% | `fig4/fig4c_non_otp_subtypes.csv` | pass |
| 105,331 resolved adjacent pairs | `fig4/fig4d_event_network.csv` sum | pass |
| O↔non-O/TP = 82.32%; non-O/TP↔TP = 12.36%; direct O↔TP = 2.16% | `fig4/fig4d_pair_group_summary.csv` | pass (82.3230 / 12.3648 / 2.1570%) |
| gateway CN5 / CN6 / CN7 = 16.64 / 21.08 / 49.52% | `fig5/fig5a_gateway_aggregate.csv` | pass (378 / 479 / 1125 of 2,272) |
| CN7 identity forward 95.57% pre-existing, 4.43% Fe addition | `fig5/fig5b_CN7_identity_direction.csv` | pass (475/497, 22/497) |
| CN7 identity reverse 98.09 / 1.75 / 0.16% | `fig5/fig5b_CN7_identity_direction.csv` | pass (616/628, 11/628, 1/628) |
| CN6 forward 93.46 / 6.07 / 0.47%; reverse 40.75 / 58.87 / 0.38% | `fig5/fig5b_CN6_identity_direction.csv` | pass |
| CN5 forward 96.77 / 3.23%; reverse 66.15 / 33.85% | `fig5/fig5b_CN5_identity_direction.csv` | pass |
| TP-CN7 d5–d8 = 2.227 / 2.336 / 2.463 / 2.963 Å | `fig5/fig5c_TP_CN7_geometry.csv` | pass |
| TP-CN7 ≤2.8 Å = 98.5% | `fig5/fig5c_TP_CN7_geometry.csv` | pass (98.5116%) |
| TP-CN7 persistence 0.01 / 0.04 / 0.17 / 1.97 ps | `fig5/fig5d_TP_CN7_persistence.csv` | pass |
| λ medians 0.20 / 0.55 / 0.83 / 0.96 | `fig5/fig5e_lambda_medians.csv.gz` | pass (0.201531 / 0.553446 / 0.834169 / 0.958818) |
| RMST 42.56 / 63.69 / 27.50 / 34.83 / 27.31 ps | `fig2/fig2e_rmst.csv` | pass |
| DFT barriers 0.926 / 2.092 / 0.637 / 0.832 / 0.87 eV | external DFT (not a FeC-Path table) | external |

## Values that do not match, or match only under a narrower definition

### 1. Figure 5c/5d: TP-CN7 is not all CN7

The plotted TP-CN7 values are exact. The manuscript text says "across all
identified CN7 runs" and "over 98.5% of CN7 configurations", which is broader
than the plotted subset.

From `fig5/fig5c_CN7_all_states_diagnostic.csv`:

- All identified CN7 (O + non-O/TP + TP, excluding unresolved):
  - n = 5,506,991
  - weighted d7 = 2.6284 Å
  - weighted ≤2.8 Å fraction = 81.22%
  - weighted d8 = 3.0437 Å
- All CN7 including unresolved:
  - n = 5,576,873
  - weighted d7 = 2.6370 Å
  - weighted ≤2.8 Å fraction = 80.21%

The manuscript reports 2.46 Å and 98.5%, which are the TP-CN7 values
(n = 448,954). The maximum lifetime in the plotted TP-CN7 row is 1.97 ps;
the maximum among all CN7 rows is 2.18 ps (non-O/TP).

Required correction: change the text and caption to "TP-CN7", or redraw the
panel with all CN7 and change the numbers.

### 2. Figure 5a: both axes are aggregate proportions

The plotted points are:

- CN5: (0.16637, 0.16637)
- CN6: (0.21083, 0.21083)
- CN7: (0.49516, 0.49516)

Both coordinates are the same aggregate fraction. The points therefore lie
on the diagonal by construction. The directional values are:

- forward O→TP (n = 1,017): CN5 18.29%, CN6 21.04%, CN7 48.87%; unassigned
  11.80% (NO_PATH 11.31%, NO_CLEAR 0.49%).
- reverse TP→O (n = 1,255): CN5 15.30%, CN6 21.12%, CN7 50.04%; unassigned
  13.55% (NO_PATH 11.95%, NO_CLEAR 1.59%).

The caption says the axes report forward and reverse transitions, but the
coordinates are not directional. Required correction: relabel the axes as
aggregate gateway proportions, or replot from
`fig5/fig5a_gateway_by_direction.csv`.

### 3. Figure 5b: the old packaged aggregate table is wrong for the new figure

`examples/reference_figures/main/source_tables/MainFig5_CN7_identity.csv`
still contains the old aggregate values 96.98 / 2.93 / 0.09%. The new
directional table is 95.57 / 4.43 forward and 98.09 / 1.75 / 0.16 reverse,
which is what the manuscript uses. The old file is retained only as
2026-09-15 reference material; it must not be used for the 2026-11-18
Figure 5b.

### 4. Figure 5e: bar chart of medians, caption says distributions

The panel plots median λ values for four classes and five facets. The
underlying table is `fig5e_lambda_medians.csv.gz`, a table of case medians
of frame-level λ medians. It reproduces the bars exactly. It does not
contain the full per-frame λ distribution. If the caption keeps the word
"distributions", add a per-frame histogram table; otherwise change the
caption to "median λ values".

### 5. Figure 5c eighth log gap

The 5th–7th log gaps are emitted by `mechanism__SHELL_PHYSICALITY_GLOBAL.csv`
(0.04758, 0.05299, 0.18392). The 8th value, 0.199, is a manuscript figure
annotation and is not present in the aggregate table. `fig5c_TP_CN7_log_gaps.csv`
records this explicitly. A per-frame ninth-neighbour calculation would be
needed to make the 8th bar fully software-derived.

### 6. Figure 4d 94.68% versus 94.6891%

The exact resolved O↔non-O/TP + non-O/TP↔TP count is:

- 86,713 + 13,024 = 99,737
- 99,737 / 105,331 = 94.6891%

The manuscript writes 94.68%. This is a rounding difference, not a data
disagreement, but the text should use 94.69% if it is quoting the table.

### 7. Figure 2b colour scale

The depth-time table reproduces the spatial pattern and the time evolution,
but its `local_carbon_count` is integrated over the whole surface cell and
six replicates. The manuscript colour bar reports a local three-dimensional
carbon count (1–95). The absolute colour scale therefore differs. If exact
colour values are needed, the figure-generation script or the local 3D
binning definition must be supplied.

## Panels that FeC-Path cannot reproduce

- Figure 6b, 6c, 7c — Q4. Methods 4.3.2 attributes Q4 to pyscal. FeC-Path
  contains an internal `q4_from_vectors` helper but does not emit q4 in
  `raw/descriptors.py`; `requirements.txt` does not include pyscal. The
  full run has no q4 result file. A separate pyscal run and source table are
  required.
- Figure 2f, 8, 9 — DFT/CDD/Bader/COHP.
- Figure 6a — adapted XPS.
- Figure 6d, 7a, 7b — OVITO/AMS snapshots.

## Release-level notes

- `examples/reference_figures/` is a 30-case production reference set
  (6 main + 6 baseline + 8 mechanism), not the 2026-11-18 nine-figure set.
  It is static reference material, not the current manuscript figure set.
- The manuscript has no Code Availability or Data Availability statement and
  does not mention FeC-Path in Methods. The 121.4 GB raw trajectories are not
  in the release.

## Bottom line

The core trajectory-derived numbers (population, adjacent-pair network,
gateway proportions, identity, TP-CN7 geometry/persistence, λ medians, RMST)
are supported by the tables in this directory. The paper is not yet fully
figure-reproducible as written because of the TP-CN7/all-CN7 wording, the
Figure 5a aggregate/directional mismatch, the Figure 5e "distributions"
wording, the Q4 external dependency, and the missing code/data statements.
