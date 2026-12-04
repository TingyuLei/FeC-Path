# Source data for the 2026-11-18 manuscript

This directory is the figure-centric source-data bundle for the manuscript
*Dynamic Carburization of Iron Catalysts through a Multidimensional Fe–C
Coordination Network as Revealed by Gas-Solid Nanoreactor Simulations*
(manuscript file `修改-2026.11.18-lty.docx`; SI file
`SI-修改2026.11.18-lty.docx`).

It is not a replacement for the FeC-Path 1.0.0 software package. The software
package is released separately; this directory contains the tables behind the
software-derived figure panels, so that each plotted number can be traced back
to a tabular value.

## Underlying run set

- 5 facets: Fe(100), Fe(110), Fe(111), Fe(211), Fe(310)
- 6 independent replicates per facet
- 100 ps GS-NMD protocol time, 800 K, 0.5 fs timestep
- 10,001 stored frames per trajectory (0.01 ps output spacing)
- 30 full runs, 121.4 GB raw trajectories
- Full-verification output: 30/30 cases, 14/14 stages, 46/46 frozen references,
  `release_ready=true`
- Subsurface carbon frames in the population table: 28,685,512

## How to read the directory

- `fig2/` — Figure 2 source tables
- `fig4/` — Figure 4 source tables
- `fig5/` — Figure 5 source tables
- `figures/` — Figure 5c and 5d as replotted from the tables in this bundle
- `tools/replot_fig5cd.py` — regenerates `figures/fig5c.png` and
  `figures/fig5d.png` from `fig5/`; run `python tools/replot_fig5cd.py`
- `FIGURE_SOURCE_MAP.csv` — every Figure 1–9 panel, the table that supports it,
  the producer (FeC-Path, external, or no numeric table), and the verification
  status
- `EXTERNAL_PANELS.csv` — panels that are explicitly outside the FeC-Path
  source-data scope
- `PAPER_CONSISTENCY_AUDIT.md` — point-by-point comparison against the
  manuscript text and captions, including values that need correction
- `SHA256SUMS.txt` — file-level checksums

All CSVs are UTF-8 with a header row. `.csv.gz` files are gzip-compressed CSV
and can be read directly by pandas, R, or `zcat`.

## Figure-by-figure notes

### Figure 2

- `fig2b_Fe110_carbon_count_depth_time.csv` — Fe(110) depth-time carbon
  histogram, 501 time points × 56 depth bins. `local_carbon_count` is the
  depth-bin count integrated over the whole surface cell and all six
  replicates. The manuscript heatmap uses a local three-dimensional carbon
  count for its colour bar (1–95), so the spatial pattern and time evolution
  are reproduced, but the absolute colour scale is not identical. The
  per-replicate table is provided as
  `fig2b_Fe110_by_replicate.csv.gz`.
- `fig2c_subsurface_fraction.csv` — subsurface carbon fraction at the
  0.5-layer threshold, with replicate mean and 95% CI. Exact match to the
  plotted curves.
- `fig2d_depth_probability_100ps.csv` — depth probability at 100 ps,
  normalized per facet. Exact match; Fe(110) peak is 0.2600 at −0.875 layers.
- `fig2e_rmst.csv` — primary RMST values. Exact match.

### Figure 4

- `fig4b_endpoint_calibration.csv.gz` — all 790,652 endpoint runs, including
  the 6,307 rejected runs. `accepted_stable_endpoint_run = True` selects the
  784,345 runs used in the manuscript scatter. Counts by family:
  O 109,117; TP 11,420; non-O/TP 663,808.
- `fig4c_state_population.csv` — O-type / TP-type / Non-O/TP type / Other population
  over 28,685,512 subsurface carbon frames.
- `fig4c_non_otp_subtypes.csv` — the three non-O/TP subtypes.
- `fig4c_non_otp_reason_detail.csv` — the six reason-level counts behind the
  subtype collapse.
- `fig4d_event_network.csv` — eight directed adjacent-pair edges; counts sum
  to 105,331. `fig4d_pair_group_summary.csv` collapses them to the five
  publication groups.

### Figure 5

- `fig5a_gateway_aggregate.csv` — the values actually plotted in Figure 5a
  (CN5 16.64%, CN6 21.08%, CN7 49.52%; n = 2,272). These are aggregate
  values; both axes use the same aggregate proportion, which is why the
  points lie on the diagonal.
- `fig5a_gateway_by_direction.csv` — the directional audit table. Forward
  O→TP: CN5 186/1017 = 18.29%, CN6 214/1017 = 21.04%, CN7 497/1017 = 48.87%;
  reverse TP→O: CN5 192/1255 = 15.30%, CN6 265/1255 = 21.12%, CN7
  628/1255 = 50.04%. The remainder is `NO_PATH_FRAMES` (11.31% forward,
  11.95% reverse) and `NO_CLEAR` (0.49%, 1.59%).
- `fig5b_gateway_identity_by_direction.csv` — CN5/CN6/CN7 identity families
  separately for O→TP and TP→O; the three per-gateway CSVs are convenience
  extracts.
- `fig5c_TP_CN7_geometry.csv` — the TP-type CN7 shell-physicality row
  (n = 448,954): d5 = 2.2271 Å, d6 = 2.3357 Å, d7 = 2.4629 Å,
  d8 = 2.9627 Å; ≤2.8 Å fraction = 98.5116%. This is the subset used as an SI
  contrast; it is not the CN7 population.
- `fig5c_CN7_all_states_diagnostic.csv` — CN7 geometry and composition by
  class, plus the `ALL_IDENTIFIED_CN7` (n = 5,506,991) and
  `ALL_CN7_WITH_UNRESOLVED` (n = 5,576,873) merged rows. The merged row is the
  one Figure 5c is drawn from: d5–d8 = 2.4006 / 2.5111 / 2.6284 / 3.0437 Å,
  g5 / g6 / g7 = 0.0456 / 0.0463 / 0.1469, d7 ≤ 2.80 Å for 81.22% of frames.
  It is reproduced exactly by weighting the per-class rows with `frame_count`.
- `fig5c_TP_CN7_log_gaps.csv` — g5, g6, g7 for the TP-type subset. The former
  eighth entry (0.199) was a figure annotation with no table behind it and has
  been removed; the panel shows three gaps.
- `fig5d_TP_CN7_persistence.csv` — TP-type CN7 persistence: median 0.01 ps,
  p90 0.04 ps, p99 0.17 ps, max 1.97 ps, n = 188,753. This is the SI contrast,
  and 1.97 ps is the number that must not be quoted for all CN7.
- `fig5d_CN7_all_states_diagnostic.csv` — per-class CN7 persistence plus two
  merged rows. `ALL_IDENTIFIED_CN7` pools the (state, CN) runs of
  O-type + Non-O/TP type + TP-type: 2,118,813 runs, median 0.02 ps,
  p90 0.05 ps, p99 0.16 ps, max 2.18 ps, 46.9% single-frame.
  `ALL_IDENTIFIED_CN7_CONTINUOUS` merges adjacent CN7 blocks across a change
  of core type: 1,805,502 runs, median 0.02 ps, p90 0.06 ps, p99 0.21 ps,
  max 2.81 ps, 42.1% single-frame. `run_definition` marks which is which.
- `fig5d_CN7_run_histogram.csv` — the duration histogram behind Figure 5d,
  0.01 ps bins, both definitions. Saved frames are 0.01 ps apart, so the bins
  are lossless and the ECDF is exact.
- `fig5e_lambda_medians.csv.gz` — global and per-facet λ medians for O,
  intermediate band, distorted TP-like, and TP. These are the bar values in
  Figure 5e.
- `fig5e_lambda_case_medians.csv.gz` — the 30 per-case λ medians behind the
  global/facet summaries.

## What is not in this bundle

The following panels are not FeC-Path outputs and are not represented here as
software source data:

- Figure 2f — DFT barrier.
- Figure 6a — adapted experimental XPS.
- Figure 6b, 6c, 7c — Q4 distributions/evolution. The manuscript Methods
  attributes Q4 to pyscal; FeC-Path's `requirements.txt` does not include
  pyscal and its `raw/descriptors.py` does not emit q4. There is no
  FeC-Path q4 table to upload.
- Figure 6d, 7a, 7b — OVITO/AMS structural snapshots.
- Figure 8 and Figure 9 — DFT/CDD/Bader/COHP data.
- Figure 1a, 2a, 3a, 3b — schematic or visualization panels with no numeric
  table.

The 121.4 GB raw trajectories are not included in this directory. They are
the input data, not source tables for the figure panels.

## Minimum corrections before the manuscript can claim full Figure 1–9 reproducibility

1. Figure 5c and 5d are now drawn on all resolved CN7. The manuscript sentence
   that refers to all CN7 must therefore read 2.63 Å and 81.2% instead of
   2.46 Å and 98.5%, and the persistence sentence must name its definition
   (continuous: 0.02 / 0.06 / 0.21 ps, max 2.81 ps; state-segmented:
   0.02 / 0.05 / 0.16 ps, max 2.18 ps) instead of 1.97 ps. 2.46 Å, 98.5% and
   1.97 ps remain correct for the TP-type subset in the SI.
2. Figure 5a uses aggregate proportions on both axes. The caption describes
   forward/reverse symmetry, but the plotted coordinates are not the
   directional values. Either label the axes as aggregate proportions, or
   replot with the directional table.
3. Figure 5e is a bar chart of median λ values, but the caption says
   "distributions". Change the caption, or add the per-frame distributions.
4. Figure 4d writes 94.68% for the resolved O↔non-O/TP + non-O/TP↔TP
   fraction; the exact value is 99,737 / 105,331 = 94.6891%.
5. Figure 5c's eighth log gap has been removed. The software aggregate table
   stops at g7, and recomputing an 8|9 gap from the mean neighbour distances
   gives 0.073 for the TP-type subset — smaller than the 7th gap — so the 0.199
   bar had no table behind it. A ninth-neighbour column would be needed to
   support an eighth bar.
6. Q4 panels (6b, 6c, 7c) need a separate pyscal-derived source table and a
   clear Methods statement; FeC-Path alone cannot reproduce them.
7. The manuscript currently has no Code Availability or Data Availability
   statement and does not mention FeC-Path in Methods. The software release
   and this source-data bundle should be cited there.

## Recommended citation

FeC-Path 1.0.0, manuscript source data for the 2026-11-18 Fe–C coordination
network paper, Gitee release `v1.0.0`.
