from __future__ import annotations

from pathlib import Path
from typing import Any, Callable

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm

MOBILE_DZ_A = 0.20
SURFACE_DEPTH_A = 0.0
COLORS = ["#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3", "#937860"]

plt.rcParams.update(
    {
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "legend.fontsize": 7,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "axes.linewidth": 0.8,
    }
)


def _save(fig: plt.Figure, path: Path) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)
    return str(path)


def _finite(*arrays: np.ndarray) -> np.ndarray:
    mask = np.ones(arrays[0].shape, dtype=bool)
    for a in arrays:
        mask &= np.isfinite(a)
    return mask


def _sample(values: np.ndarray, limit: int = 250_000) -> np.ndarray:
    flat = np.asarray(values, dtype=float).reshape(-1)
    flat = flat[np.isfinite(flat)]
    if flat.size > limit:
        stride = int(np.ceil(flat.size / limit))
        flat = flat[::stride]
    return flat


def _case_label(case: dict[str, Any]) -> str:
    return f"{case['surface']} {case['replicate']}"


def _relative_time(cases: list[dict[str, Any]]) -> bool:
    return len(cases) > 1


def _time_x(case: dict[str, Any], relative: bool) -> np.ndarray:
    t = np.asarray(case["time_ps"], dtype=float)
    if relative and t.size > 1:
        return (t - t[0]) / max(float(t[-1] - t[0]), 1e-12)
    return t


def _panel_time(
    ax: plt.Axes,
    cases: list[dict[str, Any]],
    values: Callable[[dict[str, Any]], np.ndarray],
    ylabel: str,
    title: str,
    *,
    relative: bool,
) -> None:
    for i, case in enumerate(cases):
        x = _time_x(case, relative)
        y = np.asarray(values(case), dtype=float)
        ax.plot(x, y, color=COLORS[i % len(COLORS)], lw=1.1, alpha=0.85)
    ax.set_xlabel("relative time (fraction of excerpt)" if relative else "relative time (ps)")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(alpha=0.15, lw=0.6)


def _composition(cases: list[dict[str, Any]]) -> tuple[list[str], np.ndarray]:
    labels = ["O-like", "Intermediate", "TP-like", "Unresolved"]
    counts = np.zeros(4, dtype=float)
    for case in cases:
        comp = case["composition"]
        counts += np.asarray(
            [comp.get("o_like", 0), comp.get("intermediate", 0), comp.get("tp_like", 0), comp.get("unresolved", 0)],
            dtype=float,
        )
    total = counts.sum()
    return labels, (counts / total * 100.0) if total else counts


def _state_space(ax: plt.Axes, cases: list[dict[str, Any]], title: str) -> None:
    xs: list[np.ndarray] = []
    ys: list[np.ndarray] = []
    for case in cases:
        x = np.asarray(case["nearest_fe"], dtype=float).reshape(-1)
        y = np.asarray(case["scores"], dtype=float).reshape(-1)
        mask = _finite(x, y)
        xs.append(x[mask])
        ys.append(y[mask])
    x = _sample(np.concatenate(xs))
    y = _sample(np.concatenate(ys))
    h = ax.hist2d(x, y, bins=(100, 100), cmap="viridis", norm=LogNorm(), cmin=1)
    ax.set_xlabel("nearest Fe-C distance (A)")
    ax.set_ylabel("geometry signed score")
    ax.set_title(title)
    return h


def _hist(ax: plt.Axes, values: np.ndarray, xlabel: str, title: str, bins: int = 80) -> None:
    v = _sample(values)
    ax.hist(v, bins=bins, color="#4C72B0", alpha=0.9)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("count")
    ax.set_title(title)


def _band(
    ax: plt.Axes,
    cases: list[dict[str, Any]],
    matrix_get: Callable[[dict[str, Any]], np.ndarray],
    ylabel: str,
    title: str,
    *,
    relative: bool,
    percentiles: tuple[float, float, float] = (10, 50, 90),
) -> None:
    low_p, mid_p, high_p = percentiles
    for i, case in enumerate(cases):
        x = _time_x(case, relative)
        mat = np.asarray(matrix_get(case), dtype=float)
        lo = np.nanpercentile(mat, low_p, axis=1)
        mid = np.nanpercentile(mat, mid_p, axis=1)
        hi = np.nanpercentile(mat, high_p, axis=1)
        color = COLORS[i % len(COLORS)]
        ax.fill_between(x, lo, hi, color=color, alpha=0.18 if len(cases) == 1 else 0.10, lw=0)
        ax.plot(x, mid, color=color, lw=1.3, label=_case_label(case) if len(cases) <= 3 else None)
    ax.set_xlabel("relative time (fraction of excerpt)" if relative else "relative time (ps)")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(alpha=0.15, lw=0.6)
    if len(cases) <= 3:
        ax.legend(frameon=False)


def build_demo_figures(
    cases: list[dict[str, Any]],
    output: Path,
    *,
    single_case: bool,
) -> tuple[list[str], list[dict[str, Any]]]:
    """Create a descriptive figure set for the partial demo.

    The panels intentionally mirror the *types* of the full workflow figures
    (state space, coordination composition, shell geometry, depth landscape,
    motion activity, structural snapshots) without implying that event
    detection, calibration, or cross-case statistics were performed.
    """
    out = Path(output)
    fig_dir = out / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    relative = len(cases) > 1
    paths: list[str] = []
    index: list[dict[str, Any]] = []

    def add(path: str, name: str, panels: str, analog: str, caveat: str) -> None:
        if path not in paths:
            paths.append(path)
        index.append(
            {
                "figure": name,
                "panels": panels,
                "analogous_full_workflow_figure": analog,
                "demo_caveat": caveat,
            }
        )

    # 1. Overview: penetration, depth, composition, state space, shell and depth distributions
    fig, axes = plt.subplots(2, 3, figsize=(11.2, 6.4))
    _panel_time(
        axes[0, 0],
        cases,
        lambda c: (np.asarray(c["depth_a"], float) > SURFACE_DEPTH_A).mean(axis=1) * 100,
        "subsurface carbon (%)",
        "Subsurface carbon fraction",
        relative=relative,
    )
    _band(
        axes[0, 1],
        cases,
        lambda c: c["depth_a"],
        "depth below top Fe (A)",
        "Carbon depth percentile band",
        relative=relative,
    )
    labels, pct = _composition(cases)
    axes[0, 2].bar(labels, pct, color=["#4C72B0", "#8172B3", "#DD8452", "#BBBBBB"])
    axes[0, 2].set_ylabel("frame-carbon (%)")
    axes[0, 2].set_title("Local geometry composition")
    axes[0, 2].tick_params(axis="x", rotation=20)
    h = _state_space(axes[1, 0], cases, "State space (single-case)")
    fig.colorbar(h[3], ax=axes[1, 0], label="log10 count")
    _hist(
        axes[1, 1],
        np.concatenate([np.asarray(c["nearest_fe"], float).reshape(-1) for c in cases]),
        "nearest Fe-C distance (A)",
        "Nearest Fe-C distance",
    )
    _hist(
        axes[1, 2],
        np.concatenate([np.asarray(c["depth_a"], float).reshape(-1) for c in cases]),
        "depth below top Fe (A)",
        "Carbon depth distribution",
    )
    paths.append(_save(fig, fig_dir / "DemoFig01_overview.png"))
    add(
        paths[-1],
        "DemoFig01_overview.png",
        "subsurface fraction; depth band; geometry composition; state space; Fe-C distance; depth histogram",
        "MainFig2 + MainFig3 + MainFig5",
        "single-case descriptive panels; no facet comparison, event detection, or calibration",
    )

    # 2. Carbon penetration and depth evolution
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.8))
    _panel_time(
        axes[0],
        cases,
        lambda c: (np.asarray(c["depth_a"], float) > SURFACE_DEPTH_A).mean(axis=1) * 100,
        "subsurface carbon (%)",
        "Carbon penetration",
        relative=relative,
    )
    _band(
        axes[1],
        cases,
        lambda c: c["depth_a"],
        "depth below top Fe (A)",
        "Depth percentiles (10-50-90%)",
        relative=relative,
    )
    paths.append(_save(fig, fig_dir / "DemoFig02_carbon_depth.png"))
    add(
        paths[-1],
        "DemoFig02_carbon_depth.png",
        "subsurface fraction; depth percentile band",
        "MainFig2 facet carbon penetration",
        "only the case(s) supplied; no five-facet accessibility comparison",
    )

    # 3. Local coordination landscape
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.8))
    labels, pct = _composition(cases)
    axes[0].bar(labels, pct, color=["#4C72B0", "#8172B3", "#DD8452", "#BBBBBB"])
    axes[0].set_ylabel("frame-carbon (%)")
    axes[0].set_title("Descriptive geometry composition")
    axes[0].tick_params(axis="x", rotation=20)
    _hist(
        axes[1],
        np.concatenate([np.asarray(c["scores"], float).reshape(-1) for c in cases]),
        "geometry signed score (O-like < 0 < TP-like)",
        "Geometry score distribution",
    )
    paths.append(_save(fig, fig_dir / "DemoFig03_coordination_landscape.png"))
    add(
        paths[-1],
        "DemoFig03_coordination_landscape.png",
        "geometry composition; geometry score histogram",
        "MainFig3 local Fe-C coordination landscape",
        "score-bin description only; full workflow applies topology-confirmed O/TP/non-O/TP taxonomy",
    )

    # 4. State-space density
    fig, ax = plt.subplots(figsize=(5.8, 4.8))
    h = _state_space(ax, cases, "Local state space")
    fig.colorbar(h[3], ax=ax, label="log10 count")
    paths.append(_save(fig, fig_dir / "DemoFig04_state_space.png"))
    add(
        paths[-1],
        "DemoFig04_state_space.png",
        "2D density of nearest Fe-C distance versus geometry score",
        "Fig1_state_space",
        "descriptive density; no endpoint/event classification",
    )

    # 5. Shell geometry
    fig, axes = plt.subplots(2, 2, figsize=(9.6, 6.4))
    _band(
        axes[0, 0],
        cases,
        lambda c: c["nearest_fe"],
        "nearest Fe-C distance (A)",
        "Nearest Fe-C distance over time",
        relative=relative,
    )
    _band(
        axes[0, 1],
        cases,
        lambda c: c["sixth_distance"],
        "sixth-neighbor distance (A)",
        "Sixth Fe-C distance over time",
        relative=relative,
    )
    _band(
        axes[1, 0],
        cases,
        lambda c: c["scores"],
        "geometry signed score",
        "Geometry score over time",
        relative=relative,
    )
    rank_values = []
    for rank in range(6):
        vals = np.concatenate([np.asarray(c["distances"], float)[:, :, rank].reshape(-1) for c in cases])
        vals = _sample(vals)
        rank_values.append(np.nanmedian(vals))
    axes[1, 1].bar(np.arange(1, 7), rank_values, color="#4C72B0")
    axes[1, 1].set_xlabel("Fe neighbor rank")
    axes[1, 1].set_ylabel("median distance (A)")
    axes[1, 1].set_title("Shell distance profile")
    paths.append(_save(fig, fig_dir / "DemoFig05_shell_geometry.png"))
    add(
        paths[-1],
        "DemoFig05_shell_geometry.png",
        "nearest distance; sixth distance; geometry score; rank 1-6 distance profile",
        "MainFig5 shell geometry + Fig2_TP_shell_physicality",
        "geometric shell profile only; no Fe-neighbor identity or CN classification",
    )

    # 6. Depth landscape (first case)
    case = cases[0]
    depth = np.asarray(case["depth_a"], float)
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 3.9), gridspec_kw={"width_ratios": [1.35, 1]})
    extent = [case["time_ps"][0], case["time_ps"][-1], 0, depth.shape[1]]
    im = axes[0].imshow(
        depth.T,
        aspect="auto",
        origin="lower",
        extent=extent,
        cmap="magma",
        vmin=np.nanpercentile(depth, 2),
        vmax=np.nanpercentile(depth, 98),
    )
    axes[0].set_xlabel("relative time (ps)")
    axes[0].set_ylabel("carbon index")
    axes[0].set_title(f"Depth landscape ({_case_label(case)})")
    fig.colorbar(im, ax=axes[0], label="depth (A)")
    _band(
        axes[1],
        [case],
        lambda c: c["depth_a"],
        "depth below top Fe (A)",
        "Depth percentile band",
        relative=False,
    )
    if len(cases) > 1:
        fig.suptitle("Depth landscape shown for the first case only", fontsize=9)
    paths.append(_save(fig, fig_dir / "DemoFig06_depth_landscape.png"))
    add(
        paths[-1],
        "DemoFig06_depth_landscape.png",
        "carbon-index depth heatmap; depth percentiles",
        "MainFig6 structural progression",
        "first case only; no CN7/identity or event overlay",
    )

    # 7. Motion activity (vertical component; avoids periodic x/y jumps)
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.8))
    dz_values = np.concatenate([np.asarray(c["vertical_displacement"], float).reshape(-1) for c in cases])
    dz = _sample(dz_values, 300_000)
    axes[0].hist(dz[dz > 0], bins=np.logspace(-3, 0.3, 60), color="#4C72B0", alpha=0.9)
    axes[0].set_xscale("log")
    axes[0].set_yscale("log")
    axes[0].axvline(MOBILE_DZ_A, color="#C44E52", ls="--", lw=1)
    axes[0].set_xlabel("|vertical displacement| per frame (A)")
    axes[0].set_ylabel("count")
    axes[0].set_title("Carbon vertical motion")
    _panel_time(
        axes[1],
        cases,
        lambda c: (np.asarray(c["vertical_displacement"], float) > MOBILE_DZ_A).mean(axis=1) * 100,
        "mobile carbon (%)",
        f"Mobile fraction (|dz| > {MOBILE_DZ_A:.2f} A/frame)",
        relative=relative,
    )
    paths.append(_save(fig, fig_dir / "DemoFig07_motion_activity.png"))
    add(
        paths[-1],
        "DemoFig07_motion_activity.png",
        "vertical displacement histogram; mobile fraction",
        "Fig6_subsurface_motion_coverage",
        "vertical component only; no event network, gate, or path reconstruction",
    )

    # 8. Structural snapshots (single case only)
    if single_case and case.get("snapshots"):
        snaps = case["snapshots"]
        fig, axes = plt.subplots(1, len(snaps), figsize=(12.0, 3.6), sharey=True)
        for ax, snap in zip(np.atleast_1d(axes), snaps):
            symbols = snap["symbols"]
            pos = snap["positions"]
            z = pos[:, 2]
            depth_snap = snap["surface_z"] - z
            fe = symbols == "Fe"
            carbon = symbols == "C"
            ax.scatter(pos[fe, 0], z[fe], s=2, c="#B0B0B0", alpha=0.55, lw=0, label="Fe")
            sc = ax.scatter(
                pos[carbon, 0],
                z[carbon],
                s=8,
                c=depth_snap[carbon],
                cmap="magma",
                vmin=np.nanpercentile(depth_snap[carbon], 2),
                vmax=np.nanpercentile(depth_snap[carbon], 98),
                alpha=0.9,
                lw=0,
                label="C",
            )
            ax.set_title(f"frame {snap['index']}")
            ax.set_xlabel("x (A)")
            ax.set_aspect("equal", adjustable="datalim")
            if ax is np.atleast_1d(axes)[0]:
                ax.set_ylabel("z (A)")
        fig.colorbar(sc, ax=np.atleast_1d(axes)[-1], label="C depth (A)")
        paths.append(_save(fig, fig_dir / "DemoFig08_structural_snapshots.png"))
        add(
            paths[-1],
            "DemoFig08_structural_snapshots.png",
            "side-view Fe/C snapshots at first, middle, last frame",
            "MainFig6 structural progression",
            "one case, no trajectory-averaged structural order parameter",
        )

    # 9. Surface reference
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.8))
    _panel_time(
        axes[0],
        cases,
        lambda c: c["surface_z"],
        "top-Fe reference z (A)",
        "Surface reference z",
        relative=relative,
    )
    ref_counts = [case["surface_fe_count"] for case in cases]
    axes[1].bar([_case_label(c) for c in cases], ref_counts, color="#4C72B0")
    axes[1].set_ylabel("Fe atoms in top reference")
    axes[1].set_title("Top-Fe reference size")
    axes[1].tick_params(axis="x", rotation=20)
    paths.append(_save(fig, fig_dir / "DemoFig09_surface_reference.png"))
    add(
        paths[-1],
        "DemoFig09_surface_reference.png",
        "surface z trace; top-reference atom count",
        "Baseline_S1 reference calibration",
        "heuristic top 7% Fe reference; not the production fixed reference",
    )

    # 10. Geometry-depth map
    fig, ax = plt.subplots(figsize=(5.8, 4.8))
    x = np.concatenate([np.asarray(c["depth_a"], float).reshape(-1) for c in cases])
    y = np.concatenate([np.asarray(c["scores"], float).reshape(-1) for c in cases])
    mask = _finite(x, y)
    h = ax.hist2d(_sample(x[mask]), _sample(y[mask]), bins=(100, 100), cmap="viridis", norm=LogNorm(), cmin=1)
    ax.set_xlabel("depth below top Fe (A)")
    ax.set_ylabel("geometry signed score")
    ax.set_title("Geometry versus depth")
    fig.colorbar(h[3], ax=ax, label="log10 count")
    paths.append(_save(fig, fig_dir / "DemoFig10_geometry_depth_map.png"))
    add(
        paths[-1],
        "DemoFig10_geometry_depth_map.png",
        "2D density of geometry score versus depth",
        "Fig7_OTP_shape_map",
        "descriptive single-case map; no calibrated O-TP shape coordinate",
    )

    pd.DataFrame(index).to_csv(out / "results" / "DEMO_FIGURE_INDEX.csv", index=False)
    _write_captions(fig_dir / "CAPTIONS.md", index, cases)
    return paths, index


def _write_captions(path: Path, index: list[dict[str, Any]], cases: list[dict[str, Any]]) -> None:
    lines = [
        "# FeC-Path partial-demo figure captions",
        "",
        "These figures are descriptive outputs for one or a few input cases. They are not a scientific release: no endpoint calibration, event detection, cross-case statistics, Fe-neighbor identity assignment, or paper package is produced.",
        "",
        f"Cases: {', '.join(_case_label(c) for c in cases)}.",
        "",
    ]
    for item in index:
        lines.append(f"## {item['figure']}")
        lines.append("")
        lines.append(f"- Panels: {item['panels']}.")
        lines.append(f"- Analogous full-workflow figure: {item['analogous_full_workflow_figure']}.")
        lines.append(f"- Demo limitation: {item['demo_caveat']}.")
        lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")
