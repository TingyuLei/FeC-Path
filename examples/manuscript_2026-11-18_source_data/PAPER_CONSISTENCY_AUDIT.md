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

### 1. Figure 5c/5d are drawn on all resolved CN7, not on a subset

Fig. 5c and 5d make a statement about over-coordination as a class: how far the
seventh Fe–C neighbour sits, and how long that shell survives. The population
is therefore the union of resolved CN7 frames over every core type. It is not
the TP-type subset, and it is not conditioned on the Fig. 5a transition events.

Resolved CN7 (O-type + Non-O/TP type + TP-type, unresolved excluded),
n = 5,506,991 frames, `fig5/fig5c_CN7_all_states_diagnostic.csv` row
`ALL_IDENTIFIED_CN7`:

- d5 / d6 / d7 / d8 = 2.4006 / 2.5111 / 2.6284 / 3.0437 Å
- g5 / g6 / g7 = 0.0456 / 0.0463 / 0.1469
- d7 ≤ 2.80 / 3.00 / 3.20 Å = 81.22 / 94.79 / 99.77%
- the 7|8 gap is 3.2x the two preceding gaps, so the discontinuity is not an
  artefact of the TP-type template match

Including unresolved frames (`ALL_CN7_WITH_UNRESOLVED`, n = 5,576,873) gives
d7 = 2.6370 Å and 80.21% below 2.80 Å; the conclusion is unchanged.

Per class, `fig5/fig5c_CN7_all_states_diagnostic.csv`:

| Class | n | mean d7 (Å) | d7 ≤ 2.80 Å |
|---|---|---|---|
| O-type | 406,121 | 2.5844 | 94.36% |
| TP-type | 448,954 | 2.4629 | 98.51% |
| Non-O/TP type | 4,651,916 | 2.6483 | 78.41% |
| Other (unresolved) | 69,882 | 3.3110 | 0.00% |

The TP-type subset is the most compact end of the distribution (8.15% of
resolved CN7 frames). Its values are exact and are kept as an SI contrast in
`fig5c_TP_CN7_geometry.csv`, but it cannot stand in for CN7 as a class. The
manuscript values 2.46 Å and 98.5% belong to that subset and must be restated
as 2.63 Å and 81.2% when the sentence refers to all CN7.

Run duration is reported under two definitions, both in
`fig5/fig5d_CN7_all_states_diagnostic.csv` and
`fig5/fig5d_CN7_run_histogram.csv`:

| Definition | runs | median | p90 | p99 | max | single frame |
|---|---|---|---|---|---|---|
| continuous CN7 episode | 1,805,502 | 0.02 ps | 0.06 ps | 0.21 ps | 2.81 ps | 42.1% |
| segmented by frame state | 2,118,813 | 0.02 ps | 0.05 ps | 0.16 ps | 2.18 ps | 46.9% |

The segmented row is the frozen software definition in
`results/mechanism/FRAME_STATE_CN_RUN_LIFETIME_GLOBAL.csv`, where a run is a
maximal block of frames sharing the same (frame state, CN). The continuous row
merges adjacent CN7 blocks across a change of core type, which is the physical
object of the sentence "the CN7 shell persists for". The difference is small;
the choice must be stated in the caption. The 1.97 ps currently in the
manuscript is the TP-type segmented maximum and matches neither row.

A histogram is shipped rather than only quantiles so that the ECDF can be
rebuilt exactly: durations are integer multiples of the 0.01 ps save interval,
so 0.01 ps binning is lossless. `tools/replot_fig5cd.py` regenerates both
panels from the tables in this directory.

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

### 5. Figure 5c eighth log gap removed

The software aggregate table `mechanism__SHELL_PHYSICALITY_GLOBAL.csv` emits
the 5th–7th log gaps only. The former 0.199 bar for the 8|9 gap could not be
reproduced from any shipped table: recomputing it from the mean neighbour
distances gives 0.073 for the TP-type subset, i.e. smaller than the 7th gap,
which removes the one feature that made an eighth bar look interesting. The
row has been deleted from `fig5c_TP_CN7_log_gaps.csv` and the panel now shows
g5–g7. A ninth-neighbour column would have to be added to the descriptor stage
to support an 8th bar.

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
gateway proportions, identity, CN7 geometry/persistence, λ medians, RMST)
are supported by the tables in this directory. Fig. 5c/5d are now drawn on all
resolved CN7 with a merged row and a shipped duration histogram, so the panels
are reproducible from the tables as shipped; the manuscript text still needs
2.63 Å / 81.2% and the chosen duration definition. Remaining gaps are the
Figure 5a aggregate/directional mismatch, the Figure 5e "distributions"
wording, the Q4 external dependency, and the missing code/data statements.
