from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from ..provenance import sha256_file, write_json
from ..science import VERSION


SURFACES = ["Fe100", "Fe110", "Fe111", "Fe211", "Fe310"]
SURFACE_LABEL = {
    "Fe100": "Fe(100)",
    "Fe110": "Fe(110)",
    "Fe111": "Fe(111)",
    "Fe211": "Fe(211)",
    "Fe310": "Fe(310)",
}


def _read(path: Path) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(path)
    return pd.read_csv(path, low_memory=False)


def _save_png(fig, root: Path, stem: str, dpi: int) -> Path:
    p = root / f"{stem}.png"
    fig.savefig(p, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return p


def _write_figure_manifest(
    manifest_dir: Path,
    figure_id: str,
    png_path: Path,
    source_tables: list[str],
    caption: str,
    category: str,
    plot_notes: str,
) -> dict[str, Any]:
    payload = {
        "figure_id": figure_id,
        "category": category,
        "software_version": VERSION,
        "format": "png",
        "png_file": png_path.name,
        "png_sha256": sha256_file(png_path),
        "png_size_bytes": int(png_path.stat().st_size),
        "source_tables": source_tables,
        "caption": caption,
        "plot_notes": plot_notes,
    }
    write_json(manifest_dir / f"{figure_id}.json", payload)
    return payload


def generate_baseline_figures(
    engine_root: Path,
    outdir: Path,
    formats: tuple[str, ...] = ("png",),
    dpi: int = 600,
) -> dict[str, Any]:
    if tuple(formats) != ("png",):
        raise ValueError("Baseline figure policy is png-only in FINAL")

    engine = Path(engine_root).resolve()
    root = Path(outdir).resolve()
    root.mkdir(parents=True, exist_ok=True)
    source = root / "source_tables"
    source.mkdir(exist_ok=True)
    manifest_dir = root / "figure_manifests"
    manifest_dir.mkdir(exist_ok=True)
    made: list[Path] = []
    captions: dict[str, str] = {}
    specs: list[dict[str, Any]] = []

    # K1: facet-dependent carburization kinetics.
    curves = _read(engine / "07_carburization_kinetics" / "penetration_time_series_by_surface.csv")
    subset = curves[curves["metric"] == "current_penetration_fraction"].copy()
    if "threshold_layers" in subset.columns:
        primary = float(subset["threshold_layers"].dropna().min())
        if np.any(np.isclose(subset["threshold_layers"], 0.5)):
            primary = 0.5
        subset = subset[np.isclose(subset["threshold_layers"], primary)].copy()
    source1 = source / "K1_current_penetration.csv"
    subset.to_csv(source1, index=False)

    rmst = _read(engine / "07_carburization_kinetics" / "kinetics_summary_by_surface.csv")
    rmst = rmst[rmst["metric"] == "primary_rmst_ps"].copy()
    source2 = source / "K1_RMST.csv"
    rmst.to_csv(source2, index=False)

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5), constrained_layout=True)
    for surf in SURFACES:
        g = subset[subset["surface"] == surf].sort_values("time_ps")
        if g.empty:
            continue
        axes[0].plot(g["time_ps"], g["replicate_mean"], label=SURFACE_LABEL[surf])
        if {"replicate_ci95_low", "replicate_ci95_high"}.issubset(g.columns):
            axes[0].fill_between(
                g["time_ps"],
                g["replicate_ci95_low"],
                g["replicate_ci95_high"],
                alpha=0.15,
            )
    axes[0].set_xlabel("Protocol time (ps)")
    axes[0].set_ylabel("Current subsurface carbon fraction")
    axes[0].set_title("Facet-dependent carburization")
    axes[0].set_ylim(0, 1)
    axes[0].legend(frameon=False, fontsize=8)

    order = {s: i for i, s in enumerate(SURFACES)}
    rmst["order"] = rmst["surface"].map(order)
    rmst = rmst.sort_values("order")
    x = np.arange(len(rmst))
    y = rmst["replicate_mean"].to_numpy(float)
    low_col = "bootstrap_ci95_low" if "bootstrap_ci95_low" in rmst.columns else "replicate_ci95_low"
    high_col = "bootstrap_ci95_high" if "bootstrap_ci95_high" in rmst.columns else "replicate_ci95_high"
    if low_col in rmst.columns and high_col in rmst.columns:
        low = y - rmst[low_col].to_numpy(float)
        high = rmst[high_col].to_numpy(float) - y
        axes[1].errorbar(x, y, yerr=np.vstack([low, high]), fmt="o", capsize=4)
    else:
        axes[1].plot(x, y, marker="o", linestyle="none")
    axes[1].set_xticks(x, [SURFACE_LABEL.get(s, s) for s in rmst["surface"]], rotation=20)
    axes[1].set_ylabel("Restricted mean first-passage time (ps)")
    axes[1].set_title("Sustained subsurface first passage")
    p = _save_png(fig, root, "Baseline_K1_facet_kinetics", dpi)
    made.append(p)
    captions["Baseline_K1_facet_kinetics"] = (
        "Facet-dependent carburization kinetics. This layer is independent of the mechanism reinterpretation; time is the biased GS-NMD protocol time."
    )
    specs.append(_write_figure_manifest(
        manifest_dir,
        "Baseline_K1_facet_kinetics",
        p,
        ["source_tables/K1_current_penetration.csv", "source_tables/K1_RMST.csv"],
        captions["Baseline_K1_facet_kinetics"],
        "baseline",
        "Two-panel figure: penetration-fraction trajectories plus RMST summary.",
    ))

    # K2: depth-threshold robustness.
    depth = _read(engine / "07_carburization_kinetics" / "threshold_dependent_ranking.csv")
    sourcep = source / "K2_depth_threshold_sensitivity.csv"
    depth.to_csv(sourcep, index=False)
    fig, ax = plt.subplots(figsize=(7.5, 4.8), constrained_layout=True)
    for surf in SURFACES:
        g = depth[depth["surface"] == surf].sort_values("threshold_layers")
        if g.empty:
            continue
        ax.plot(g["threshold_layers"], g["mean_rmst_ps"], marker="o", label=SURFACE_LABEL[surf])
    ax.set_xlabel("Subsurface depth threshold (Fe layers)")
    ax.set_ylabel("Mean RMST (ps)")
    ax.set_title("Depth-threshold sensitivity of carburization kinetics")
    ax.legend(frameon=False, fontsize=8)
    p = _save_png(fig, root, "Baseline_K2_depth_sensitivity", dpi)
    made.append(p)
    captions["Baseline_K2_depth_sensitivity"] = "Depth-threshold sensitivity of the facet-dependent first-passage metric."
    specs.append(_write_figure_manifest(
        manifest_dir,
        "Baseline_K2_depth_sensitivity",
        p,
        ["source_tables/K2_depth_threshold_sensitivity.csv"],
        captions["Baseline_K2_depth_sensitivity"],
        "baseline",
        "Single-panel line chart of RMST versus subsurface depth threshold.",
    ))

    # E1: stable endpoint populations.
    endpoint_path = engine / "04_endpoint_core" / "endpoint_population_by_surface.csv"
    if not endpoint_path.is_file():
        endpoint_path = engine / "08_statistics" / "endpoint_population_by_surface.csv"
    endpoint = _read(endpoint_path)
    metrics = [
        ("stable_O_fraction_among_subsurface_carbon", "O"),
        ("stable_TP_fraction_among_subsurface_carbon", "TP"),
        ("stable_OTHER_fraction_among_subsurface_carbon", "Non-O/TP type"),
    ]
    ep_source = endpoint[endpoint["metric"].isin([m for m, _ in metrics])].copy()
    sourcep = source / "E1_endpoint_population.csv"
    ep_source.to_csv(sourcep, index=False)
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.0), sharey=True, constrained_layout=True)
    for ax, (metric, title) in zip(axes, metrics):
        for surf in SURFACES:
            g = endpoint[(endpoint["metric"] == metric) & (endpoint["surface"] == surf)].sort_values("time_ps")
            if not g.empty:
                ax.plot(g["time_ps"], g["replicate_mean"], label=SURFACE_LABEL[surf])
        ax.set_xlabel("Protocol time (ps)")
        ax.set_title(title)
        ax.set_ylim(0, 1)
    axes[0].set_ylabel("Fraction among current subsurface carbon")
    axes[-1].legend(frameon=False, fontsize=7)
    p = _save_png(fig, root, "Baseline_E1_endpoint_population", dpi)
    made.append(p)
    captions["Baseline_E1_endpoint_population"] = (
        "Residence-stable O, TP, and resolved non-O/TP endpoint populations. Endpoint populations are independent from shell CN and Fe identity."
    )
    specs.append(_write_figure_manifest(
        manifest_dir,
        "Baseline_E1_endpoint_population",
        p,
        ["source_tables/E1_endpoint_population.csv"],
        captions["Baseline_E1_endpoint_population"],
        "baseline",
        "Three aligned panels for O, TP, and resolved non-O/TP endpoint populations.",
    ))

    # E2: endpoint-confidence quality layer. Layout adjusted to avoid label/colorbar overlap.
    conf = _read(engine / "14_endpoint_confidence" / "EVENT_ENDPOINT_CONFIDENCE.csv.gz")
    recon = conf[conf["event_context_original"].isin(["O_TO_TP_RECONSTRUCTION", "TP_TO_O_RECONSTRUCTION"])].copy()
    source1 = source / "E2_endpoint_confidence_events.csv"
    recon.to_csv(source1, index=False)
    tiers = ["WEAK", "MODERATE", "STRONG"]
    matrix = (
        recon.groupby(["source_confidence", "destination_confidence"])
        .size()
        .reindex(pd.MultiIndex.from_product([tiers, tiers]), fill_value=0)
        .unstack(fill_value=0)
    )
    status_counts = (
        recon.groupby(["event_context_original", "direction_status"])
        .size()
        .rename("event_count")
        .reset_index()
    )
    source2 = source / "E2_endpoint_direction_status.csv"
    status_counts.to_csv(source2, index=False)

    fig, axes = plt.subplots(
        1,
        2,
        figsize=(11.8, 4.8),
        gridspec_kw={"width_ratios": [1.0, 1.08]},
        constrained_layout=True,
    )
    im = axes[0].imshow(matrix.to_numpy(float), aspect="auto")
    axes[0].set_xticks(np.arange(3), tiers)
    axes[0].set_yticks(np.arange(3), tiers)
    axes[0].set_xlabel("Destination confidence")
    axes[0].set_ylabel("Source confidence")
    axes[0].set_title("O<->TP endpoint-confidence matrix")
    for i in range(3):
        for j in range(3):
            axes[0].text(j, i, str(int(matrix.iloc[i, j])), ha="center", va="center", fontsize=8)
    cbar = fig.colorbar(im, ax=axes[0], fraction=0.045, pad=0.03, shrink=0.92)
    cbar.set_label("Event count", rotation=90)

    contexts = ["O_TO_TP_RECONSTRUCTION", "TP_TO_O_RECONSTRUCTION"]
    x = np.arange(len(contexts))
    confirmed = []
    provisional = []
    for ctx in contexts:
        g = status_counts[status_counts["event_context_original"] == ctx]
        confirmed.append(int(g.loc[g["direction_status"] == "ENDPOINT_DIRECTION_CONFIRMED", "event_count"].sum()))
        provisional.append(int(g.loc[g["direction_status"] == "ENDPOINT_DIRECTION_PROVISIONAL", "event_count"].sum()))
    axes[1].bar(x, confirmed, label="Confirmed")
    axes[1].bar(x, provisional, bottom=confirmed, label="Provisional")
    axes[1].set_xticks(x, ["O -> TP", "TP -> O"])
    axes[1].set_ylabel("Event count")
    axes[1].set_title("Independent endpoint-direction quality")
    axes[1].legend(frameon=False)
    p = _save_png(fig, root, "Baseline_E2_endpoint_confidence", dpi)
    made.append(p)
    captions["Baseline_E2_endpoint_confidence"] = (
        "Full-run endpoint-confidence quality layer for O<->TP reconstruction. It is independent of shell CN and Fe identity."
    )
    specs.append(_write_figure_manifest(
        manifest_dir,
        "Baseline_E2_endpoint_confidence",
        p,
        ["source_tables/E2_endpoint_confidence_events.csv", "source_tables/E2_endpoint_direction_status.csv"],
        captions["Baseline_E2_endpoint_confidence"],
        "baseline",
        "Two-panel figure: confidence matrix heatmap plus direction-status stacked bars. Layout widened to avoid label overlap.",
    ))

    # S1: static/reference calibration.
    ref = _read(engine / "03_reference_calibration" / "reference_path_audit.csv")
    sourcep = source / "S1_reference_calibration.csv"
    ref.to_csv(sourcep, index=False)
    files = list(ref["file"].dropna().astype(str).unique())
    fig, axes = plt.subplots(1, max(1, len(files)), figsize=(5.2 * max(1, len(files)), 4.2), constrained_layout=True)
    if len(files) == 1:
        axes = [axes]
    for ax, filename in zip(axes, files):
        g = ref[ref["file"].astype(str) == filename].sort_values("frame")
        ax.plot(g["frame"], g["q4_nearest_six"], marker="o")
        ax2 = ax.twinx()
        ax2.step(g["frame"], g["shell_candidate_cn"], where="mid")
        ax.set_xlabel("Reference structure index")
        ax.set_ylabel("Six-Fe core Q4")
        ax2.set_ylabel("Shell candidate CN")
        ax.set_title(filename)
    p = _save_png(fig, root, "Baseline_S1_reference_calibration", dpi)
    made.append(p)
    captions["Baseline_S1_reference_calibration"] = (
        "Reference-path calibration audit. Reference path shell candidates are positive controls, not production claims that a CN is mandatory."
    )
    specs.append(_write_figure_manifest(
        manifest_dir,
        "Baseline_S1_reference_calibration",
        p,
        ["source_tables/S1_reference_calibration.csv"],
        captions["Baseline_S1_reference_calibration"],
        "baseline",
        "Reference-structure calibration traces with dual y-axes.",
    ))

    # S2: registration sensitivity.
    reg_path = engine / "08_path_statistics" / "transport_registration_sensitivity_by_surface.csv"
    if not reg_path.is_file():
        reg_path = engine / "06_path_reconstruction" / "transport_registration_sensitivity_by_surface.csv"
    reg = _read(reg_path)
    sourcep = source / "S2_registration_sensitivity.csv"
    reg.to_csv(sourcep, index=False)
    grouped = reg.groupby(
        ["surface", "endpoint_fit_ok_fraction_threshold", "endpoint_fit_rms_max_A"],
        as_index=False,
    )["total_subsurface_count"].sum()
    grouped["setting"] = (
        grouped["endpoint_fit_ok_fraction_threshold"].map(lambda x: f"{x:.2f}")
        + " / "
        + grouped["endpoint_fit_rms_max_A"].map(lambda x: f"{x:.2f}")
    )
    settings = list(dict.fromkeys(grouped.sort_values(["endpoint_fit_ok_fraction_threshold", "endpoint_fit_rms_max_A"])["setting"].tolist()))
    fig, ax = plt.subplots(figsize=(9.3, 4.9), constrained_layout=True)
    for surf in SURFACES:
        g = grouped[grouped["surface"] == surf].copy()
        values = []
        for setting in settings:
            s = g[g["setting"] == setting]
            values.append(float(s["total_subsurface_count"].iloc[0]) if len(s) else np.nan)
        ax.plot(np.arange(len(settings)), values, marker="o", label=SURFACE_LABEL[surf])
    ax.set_xticks(np.arange(len(settings)), settings, rotation=35, ha="right")
    ax.set_xlabel("Endpoint fit-fraction / fit-RMS setting")
    ax.set_ylabel("Subsurface registration-qualified event count")
    ax.set_title("Registration sensitivity (report-only quality diagnostic)")
    ax.legend(frameon=False, fontsize=8)
    p = _save_png(fig, root, "Baseline_S2_registration_sensitivity", dpi)
    made.append(p)
    captions["Baseline_S2_registration_sensitivity"] = "Registration sensitivity is a report-only robustness layer and does not define mechanism identity."
    specs.append(_write_figure_manifest(
        manifest_dir,
        "Baseline_S2_registration_sensitivity",
        p,
        ["source_tables/S2_registration_sensitivity.csv"],
        captions["Baseline_S2_registration_sensitivity"],
        "baseline",
        "Line chart across registration-quality settings.",
    ))

    (root / "CAPTIONS.md").write_text(
        "\n\n".join(f"## {key}\n\n{value}" for key, value in captions.items()) + "\n",
        encoding="utf-8",
    )
    pd.DataFrame([
        {
            "figure_id": spec["figure_id"],
            "category": spec["category"],
            "png_file": spec["png_file"],
            "source_tables": ";".join(spec["source_tables"]),
            "caption": spec["caption"],
        }
        for spec in specs
    ]).to_csv(root / "FIGURE_INDEX.csv", index=False)
    write_json(root / "FIGURE_SPECS.json", {"figures": specs, "format_policy": "png-only", "dpi_png": int(dpi)})
    manifest = {
        "figure_policy": "validated baseline layers only; no mechanism reinterpretation performed here",
        "output_format_policy": "png-only",
        "figures": [
            {"file": str(p.relative_to(root)), "sha256": sha256_file(p), "size_bytes": int(p.stat().st_size)}
            for p in sorted(made)
        ],
        "source_tables": [
            {"file": str(p.relative_to(root)), "sha256": sha256_file(p), "size_bytes": int(p.stat().st_size)}
            for p in sorted(source.glob("*.csv"))
        ],
        "figure_manifests": [
            {"file": str(p.relative_to(root)), "sha256": sha256_file(p), "size_bytes": int(p.stat().st_size)}
            for p in sorted(manifest_dir.glob("*.json"))
        ],
    }
    write_json(root / "BASELINE_FIGURE_MANIFEST.json", manifest)
    return {
        "figure_file_count": len(made),
        "source_table_count": len(list(source.glob("*.csv"))),
        "figure_manifest_count": len(list(manifest_dir.glob("*.json"))),
        "figure_dir": str(root),
    }
