# FeC-Path 1.0.0

Repository: <https://gitee.com/TingyuLei/FeC_Path>

FeC-Path is a general post-processing and analysis engine for Fe–C molecular-dynamics trajectories in XYZ format. The shipped calibration and validation were obtained on gas–solid nanoreactor MD (GS-NMD) trajectories.

## Features

- Reads XYZ frames with species, positions, lattice, PBC, and optional extra columns.
- Computes frame-level Fe–C descriptors covering depth, local coordination, shell geometry, carbon motion, and endpoint confidence.
- Resolves interconversion events and aggregate statistics against a frozen scientific reference.
- Produces publication figures, source data, manifests, and a paper-ready package.
- Offers one-command `analyze`: the full workflow for 30 cases, or a descriptive demo for 1–29 cases.

## Requirements

- Python 3.10+ (self-test verified on Python 3.13, Windows 11; production runs were performed on Linux)
- `numpy`, `pandas`, `scipy`, `matplotlib`, `h5py`

```bash
pip install -r requirements.txt
```

Run from the repository root; `config/` and `references/` are resolved relative to it. Editable installs are not supported in 1.0.0.

## Quick start

Linux / macOS:

```bash
export PYTHONPATH="$PWD/src"
./fecpath self-test
./fecpath init PROJECT --trajectory-root /path/to/raw_xyz
./fecpath preflight PROJECT
./fecpath run PROJECT --output RESULTS --workers 30
./fecpath status RESULTS
./fecpath pack RESULTS --profile paper
```

Windows PowerShell:

```powershell
$env:PYTHONPATH="$PWD\src"
python -m fecpath.cli self-test
python -m fecpath.cli init PROJECT --trajectory-root D:\path\to\raw_xyz
python -m fecpath.cli preflight PROJECT
python -m fecpath.cli run PROJECT --output RESULTS --workers 8
```

A Windows wrapper is included:

```powershell
.\fecpath.cmd self-test
```

## One-click analysis

```bash
./fecpath analyze /path/to/raw_xyz --output RESULTS
```

`analyze` counts the input cases first:

- **30 complete cases** → the full scientific workflow, identical to `run`.
- **1–29 cases** → a descriptive, data-only partial demo: per-case descriptors, `CASE_SUMMARY.csv`, `CARBON_FRAME_TABLE.csv`, `DEMO_REPORT.json`, and `STATUS.json`. The demo is marked `scientific_release: false`; it does not perform calibration, event detection, cross-case statistics, Fe-neighbor identity assignment, paper packaging, or figure generation.

On Windows:

```powershell
python -m fecpath.cli analyze D:\path\to\raw_xyz --output RESULTS
```

`run --partial` and `preflight --partial` expose the same switch on the lower-level commands.

For GS-NMD inputs, the optional command below adds protocol-phase context to an existing validated run; generic MD trajectories do not need it:

```bash
./fecpath gsnmd-audit RESULTS
```

## Input layout

`init` expects one XYZ trajectory per case under `repeat-fin/<surface>/`:

```
raw_xyz/
  100/rep01.xyz ... rep06.xyz
  110/rep01.xyz ... rep06.xyz
  111/rep01.xyz ... rep06.xyz
  211/rep01.xyz ... rep06.xyz
  310/rep01.xyz ... rep06.xyz
```

Alternative file names accepted by `init` are listed in `_trajectory_candidates()` in `src/fecpath/project.py`. Reference carbide and pathway structures are copied into the project automatically.

## Example data

`examples/raw_xyz/111/rep01.xyz` is a 100-frame excerpt from the middle of one production trajectory (frames 4950–5049 of 10001; Fe(111), replicate 01, 2115 atoms per frame, about 35 MB). It is provided for format inspection and parser/demo testing only. It is far too short for event detection, calibration, or statistics; strict `init`/`preflight` still expect 30 cases.

```bash
./fecpath analyze examples/raw_xyz --output examples/demo_output
```

The packaged `examples/demo_output/` contains the result of this command: one case, 100 frames, 421 carbons per frame, a 42,100-row carbon-frame table, and a per-frame descriptor store. The demo is tabular only. `examples/reference_figures/` contains the original 30-case figures (6 main, 6 baseline, 8 mechanism diagnostics) as static references, together with their source tables, captions, manifests, and replot scripts. `examples/manuscript_2026-11-18_source_data/` contains the figure-centric source tables for the 2026-11-18 manuscript (Figure 1–9 panel map, software-derived tables, external-panel boundary, and consistency audit); it is separate from the historical 2026-09-15 reference figures. See `examples/README.md` for details and caveats.

## Outputs

- `RESULTS/results/` — public tables;
- `RESULTS/audit/` — frozen scientific-reference audit;
- `RESULTS/figures/` — main and diagnostic figures, source-data CSVs, per-figure manifests, replot scripts;
- `RESULTS/paper_package/` — paper staging package;
- `RESULTS/STATUS.json` — release gate.

Large intermediates are kept under `RESULTS/.engine/` for resume and full-archive use.

## Scope and limitations (1.0.0)

- **Fe–C calibration.** The released full workflow is configured for the five bcc Fe surfaces (100, 110, 111, 211, 310) with six replicates each. Another metal, facet set, or replicate count requires editing `SURFACES` and `REPLICATES` in `src/fecpath/project.py` and recalibrating the endpoint/threshold layer.
- **Time axis.** Times come from the XYZ comment when available; otherwise the parser uses 0.01 ps per frame. They are trajectory/protocol times, not experimental lifetimes or unbiased rate constants.
- **Demo is not a scientific release.** A 1–29-case run produces descriptive per-case tables only and is explicitly marked `scientific_release: false`; it does not generate figures.
- **No production trajectories included.** The repository ships code, configs, reference structures, frozen test fixtures, and a 100-frame format excerpt under `examples/`.

## Validation status

The packaged 1.0.0 release was executed end-to-end on the 30 production trajectories (5 surfaces × 6 replicates, 121.4 GB): 30/30 cases, 14/14 stage gates, `release_ready=true`, and 46/46 frozen-reference audit checks passed. Key scientific counts were identical to the 2026-09-14 production run. See `FINAL_VALIDATION_CN.md`.

## Citation

See `CITATION.cff`. A DOI will be added when the archived release is registered.

## Authors and contributions

- **Tingyu Lei** — software design, implementation, validation infrastructure, and release engineering.
- **Zhuqian Wang** — paper writing, scientific requirements, and validation design.
- **Xiaodong Wen** — supervision, funding, and scientific discussion.
- **Xingchen Liu** — supervision, funding, and scientific discussion.

## License

Apache License 2.0. See `LICENSE`.

## Contact

Tingyu Lei, leitingyu@sxicc.ac.cn
State Key Laboratory of Coal Conversion, Institute of Coal Chemistry, Chinese Academy of Sciences, Taiyuan 030001, China
