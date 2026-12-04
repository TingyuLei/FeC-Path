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


def _save_png(fig, root: Path, stem: str, dpi: int) -> Path:
    p = root / f"{stem}.png"
    fig.savefig(p, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return p


def _read(path: Path) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(path)
    return pd.read_csv(path, low_memory=False)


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


def generate_final_figures(
    output_root: Path,
    outdir: Path | None = None,
    formats: tuple[str, ...] = ("png",),
    dpi: int = 600,
    overwrite: bool = True,
) -> dict[str, Any]:
    if tuple(formats) != ("png",):
        raise ValueError("Mechanism figure policy is png-only in FINAL")

    output = Path(output_root).resolve()
    mechanism = output / "mechanism"
    non_otp = output / "non_otp_structure"
    shape_macro = output / "shape_macroepisodes"
    root = Path(outdir).resolve() if outdir else output / "24_figures"
    if root.exists() and overwrite:
        import shutil
        shutil.rmtree(root)
    root.mkdir(parents=True, exist_ok=True)
    source = root / "source_tables"
    source.mkdir(exist_ok=True)
    manifest_dir = root / "figure_manifests"
    manifest_dir.mkdir(exist_ok=True)

    made: list[Path] = []
    specs: list[dict[str, Any]] = []

    # Fig 1: frame-level structural-state composition.
    frame = _read(mechanism / "FRAME_CLASS_BY_CN_GLOBAL.csv")
    state = frame.groupby("state", as_index=False)["subsurface_frame_carbon_count"].sum()
    order = ["O", "TP", "OTHER", "UNRESOLVED"]
    label = {"O": "O-type", "TP": "TP-type", "OTHER": "Non-O/TP type", "UNRESOLVED": "Other"}
    state = state.set_index("state").reindex(order).fillna(0).reset_index()
    state["fraction"] = state["subsurface_frame_carbon_count"] / state["subsurface_frame_carbon_count"].sum()
    state["plot_label"] = state["state"].map(label)
    src = source / "Fig1_state_space.csv"
    state.to_csv(src, index=False)
    fig, ax = plt.subplots(figsize=(7.0, 4.5), constrained_layout=True)
    ax.bar(state["plot_label"], state["fraction"] * 100)
    ax.set_ylabel("Fraction of subsurface frame-carbon (%)")
    ax.set_title("Frame-level local CFe6 structural-state space")
    ax.set_ylim(0, max(45, float(state["fraction"].max() * 110)))
    ax.tick_params(axis="x", rotation=15)
    for i, y in enumerate(state["fraction"] * 100):
        ax.text(i, y + 0.8, f"{y:.1f}%", ha="center", va="bottom", fontsize=9)
    p = _save_png(fig, root, "Fig1_state_space", dpi)
    made.append(p)
    specs.append(_write_figure_manifest(
        manifest_dir,
        "Fig1_state_space",
        p,
        ["source_tables/Fig1_state_space.csv"],
        "Frame-level O-type, TP-type, Non-O/TP type (internal label OTHER), and Other (internal label UNRESOLVED) populations. This is not residence-stable occupancy.",
        "mechanism",
        "Single-panel bar chart of frame-level structural-state composition.",
    ))

    # Fig 2: TP shell-candidate physicality sensitivity.
    shell = _read(mechanism / "SHELL_PHYSICALITY_GLOBAL.csv")
    tp = shell[(shell["frame_state"] == "TP") & (shell["shell_candidate_cn"].isin(["CN6", "CN7"]))].copy()
    src = source / "Fig2_TP_shell_physicality.csv"
    tp.to_csv(src, index=False)
    cutcols = [
        ("2.8 A", "candidate_outer_le_2p8A_fraction"),
        ("3.0 A", "candidate_outer_le_3p0A_fraction"),
        ("3.2 A", "candidate_outer_le_3p2A_fraction"),
    ]
    x = np.arange(len(cutcols))
    width = 0.36
    fig, ax = plt.subplots(figsize=(7.0, 4.5), constrained_layout=True)
    for j, cn in enumerate(["CN6", "CN7"]):
        row = tp[tp["shell_candidate_cn"] == cn].iloc[0]
        vals = [float(row[c]) * 100 for _, c in cutcols]
        ax.bar(x + (j - 0.5) * width, vals, width=width, label=f"{cn} candidate")
    ax.set_xticks(x, [a for a, _ in cutcols])
    ax.set_ylabel("Candidate outer Fe within cutoff (%)")
    ax.set_title("TP shell-candidate physicality sensitivity")
    ax.set_ylim(0, 105)
    ax.legend(frameon=False)
    p = _save_png(fig, root, "Fig2_TP_shell_physicality", dpi)
    made.append(p)
    specs.append(_write_figure_manifest(
        manifest_dir,
        "Fig2_TP_shell_physicality",
        p,
        ["source_tables/Fig2_TP_shell_physicality.csv"],
        "Absolute-distance sensitivity for TP CN6/CN7 rank-gap shell candidates; cutoffs are diagnostics, not hard chemical definitions.",
        "mechanism",
        "Grouped bars comparing CN6 and CN7 shell candidates across absolute-distance cutoffs.",
    ))

    # Fig 3: event network counts.
    trans = _read(mechanism / "STABLE_STATE_TRANSITION_SUMMARY.csv")
    ev = trans.groupby("state_pair", as_index=False)["event_exists_count"].sum()
    ev = ev[ev["event_exists_count"] > 0].sort_values("event_exists_count")
    src = source / "Fig3_event_network.csv"
    ev.to_csv(src, index=False)
    fig, ax = plt.subplots(figsize=(7.5, 5.0), constrained_layout=True)
    ax.barh(ev["state_pair"].str.replace("_TO_", " -> ", regex=False), ev["event_exists_count"])
    ax.set_xlabel("Event-exists adjacent stable-state pairs")
    ax.set_title("Stable-state event network")
    p = _save_png(fig, root, "Fig3_event_network", dpi)
    made.append(p)
    specs.append(_write_figure_manifest(
        manifest_dir,
        "Fig3_event_network",
        p,
        ["source_tables/Fig3_event_network.csv"],
        "Adjacent residence-stable pair events. Event existence is independent of gateway CN interpretability.",
        "mechanism",
        "Horizontal bar chart of stable-state transition counts.",
    ))

    # Fig 4: CN6 identity decoupling.
    mech = _read(mechanism / "STABLE_PAIR_MECHANISM_CROSS_TABLE.csv")
    cn6 = mech[mech["geometric_gateway_family"] == "CN6_FIRST"].groupby("identity_family", as_index=False)["event_count"].sum()
    cn6 = cn6.sort_values("event_count", ascending=False)
    cn6["fraction"] = cn6["event_count"] / cn6["event_count"].sum()
    src = source / "Fig4_CN6_identity.csv"
    cn6.to_csv(src, index=False)
    fig, ax = plt.subplots(figsize=(7.5, 4.5), constrained_layout=True)
    ax.bar(cn6["identity_family"].str.replace("_", "\n"), cn6["fraction"] * 100)
    ax.set_ylabel("Fraction of CN6-first events (%)")
    ax.set_title("CN6 shell geometry is not equivalent to Fe exchange")
    ax.tick_params(axis="x", labelsize=8)
    p = _save_png(fig, root, "Fig4_CN6_identity", dpi)
    made.append(p)
    specs.append(_write_figure_manifest(
        manifest_dir,
        "Fig4_CN6_identity",
        p,
        ["source_tables/Fig4_CN6_identity.csv"],
        "CN6-first geometry is dominated by SAME_CORE_REORIENTATION and therefore is not synonymous with Fe exchange.",
        "mechanism",
        "Bar chart of identity-family fractions among CN6-first events.",
    ))

    # Fig 5: corrected CN7 identity among Non-O/TP-touching events.
    tc = _read(non_otp / "NON_OTP_TRANSITION_CONTEXT.csv")
    cn7 = tc[tc["geometric_gateway_family"] == "CN7_FIRST"].groupby("identity_family", as_index=False)["event_count"].sum()
    cn7 = cn7.sort_values("event_count", ascending=False)
    cn7["fraction"] = cn7["event_count"] / cn7["event_count"].sum()
    src = source / "Fig5_CN7_identity_context.csv"
    cn7.to_csv(src, index=False)
    fig, ax = plt.subplots(figsize=(8.0, 4.8), constrained_layout=True)
    names = cn7["identity_family"].str.replace("PREEXISTING_SOURCE_TOP7_NEIGHBOR", "PREEXISTING\nSOURCE-TOP7", regex=False).str.replace("_", "\n")
    ax.bar(names, cn7["fraction"] * 100)
    ax.set_ylabel("Fraction of CN7-first events touching Non-O/TP type (%)")
    ax.set_title("CN7 Fe identity after source-nearest7 context correction")
    ax.tick_params(axis="x", labelsize=7)
    p = _save_png(fig, root, "Fig5_CN7_identity_context", dpi)
    made.append(p)
    specs.append(_write_figure_manifest(
        manifest_dir,
        "Fig5_CN7_identity_context",
        p,
        ["source_tables/Fig5_CN7_identity_context.csv"],
        "Corrected CN7 identity separates a pre-existing source-nearest7 Fe from true outside-context Fe addition.",
        "mechanism",
        "Bar chart of corrected CN7 identity families for Non-O/TP type-touching events.",
    ))

    # Fig 6: stable-pair coverage of subsurface significant motion by facet.
    mm = _read(shape_macro / "MOTION_MACROEPISODE_OVERLAP_BY_CASE.csv")
    srcm = mm[mm["policy"] == "SOURCE_HYSTERESIS"]
    cov = srcm.groupby(["surface", "stable_pair_coverage_group"], as_index=False)["motion_count"].sum()
    pivot = cov.pivot(index="surface", columns="stable_pair_coverage_group", values="motion_count").fillna(0)
    for c in ["COVERED", "UNCOVERED"]:
        if c not in pivot.columns:
            pivot[c] = 0
    pivot["total"] = pivot["COVERED"] + pivot["UNCOVERED"]
    pivot["covered_fraction"] = pivot["COVERED"] / pivot["total"]
    covout = pivot.reset_index()
    src = source / "Fig6_subsurface_motion_coverage.csv"
    covout.to_csv(src, index=False)
    fig, ax = plt.subplots(figsize=(7.0, 4.5), constrained_layout=True)
    ax.bar(covout["surface"], covout["covered_fraction"] * 100)
    ax.set_ylabel("Subsurface significant-motion coverage (%)")
    ax.set_title("Stable-pair framework coverage by facet")
    ax.set_ylim(0, 100)
    for i, y in enumerate(covout["covered_fraction"] * 100):
        ax.text(i, y + 1.0, f"{y:.1f}%", ha="center", fontsize=8)
    p = _save_png(fig, root, "Fig6_subsurface_motion_coverage", dpi)
    made.append(p)
    specs.append(_write_figure_manifest(
        manifest_dir,
        "Fig6_subsurface_motion_coverage",
        p,
        ["source_tables/Fig6_subsurface_motion_coverage.csv"],
        "Stable-pair framework coverage of significant subsurface carbon motion by facet.",
        "mechanism",
        "Bar chart of significant-motion coverage by facet.",
    ))

    # Fig 7: project-specific O-TP shape map.
    shape = _read(shape_macro / "SHAPE_MAP_GLOBAL_AND_SURFACE.csv")
    g = shape[shape["scope"] == "GLOBAL"].copy()
    selected = pd.concat([
        g[(g["group_type"] == "FRAME_STATE") & (g["group_name"].isin(["O", "TP"]))],
        g[(g["group_type"] == "OTHER_REASON") & (g["group_name"].isin(["Q4_INTERMEDIATE_BAND", "TP_LIKE_Q4__TP_TEMPLATE_RMS_FAIL"]))],
        g[(g["group_type"] == "OTHER_SHELL") & (g["group_name"].isin(["CN6", "CN7"]))],
    ], ignore_index=True)
    labels = {
        ("FRAME_STATE", "O"): "O",
        ("OTHER_REASON", "Q4_INTERMEDIATE_BAND"): "O-TP intermediate",
        ("OTHER_REASON", "TP_LIKE_Q4__TP_TEMPLATE_RMS_FAIL"): "TP-like non-O/TP Fe-C coordination",
        ("FRAME_STATE", "TP"): "TP",
        ("OTHER_SHELL", "CN6"): "Non-O/TP-CN6",
        ("OTHER_SHELL", "CN7"): "Non-O/TP-CN7",
    }
    selected["plot_label"] = [labels.get((a, b), b) for a, b in zip(selected["group_type"], selected["group_name"])]
    src = source / "Fig7_OTP_shape_map.csv"
    selected.to_csv(src, index=False)
    fig, ax = plt.subplots(figsize=(7.0, 5.0), constrained_layout=True)
    ax.scatter(selected["case_median_of_lambda_medians"], selected["case_median_of_offpath_medians"], s=55)
    for _, row in selected.iterrows():
        ax.annotate(row["plot_label"], (row["case_median_of_lambda_medians"], row["case_median_of_offpath_medians"]), xytext=(5, 5), textcoords="offset points", fontsize=8)
    ax.set_xlabel("lambda_OTP (0 = O template, 1 = TP template)")
    ax.set_ylabel("Off-path RMS in calibrated template space")
    ax.set_title("O-TP structural ordering and off-path distortion")
    p = _save_png(fig, root, "Fig7_OTP_shape_map", dpi)
    made.append(p)
    specs.append(_write_figure_manifest(
        manifest_dir,
        "Fig7_OTP_shape_map",
        p,
        ["source_tables/Fig7_OTP_shape_map.csv"],
        "Project-specific template-space coordinate. lambda_OTP is not a SHAPE/CShM value and not a Bailar twist angle.",
        "mechanism",
        "Annotated scatter plot in calibrated O-TP template space.",
    ))

    # Fig 8: CN6->CN7 directional ordering sensitivity across bridge policies.
    seq = _read(shape_macro / "OT_SEQUENCE_FOCUS_GLOBAL.csv")
    xrows = []
    for policy, grp in seq[seq["sequence_label"].isin(["O_TO_OTHERSTAR_TO_TP", "TP_TO_OTHERSTAR_TO_O"])].groupby("policy"):
        both = int(grp["has_cn6_and_cn7_count"].sum())
        consistent = int(grp["direction_consistent_order_count"].sum())
        xrows.append({"policy": policy, "has_both": both, "direction_consistent": consistent, "fraction": consistent / both if both else np.nan})
    sens = pd.DataFrame(xrows)
    orderp = ["SOURCE_HYSTERESIS", "BRIDGE_0P05_PS", "BRIDGE_0P10_PS", "BRIDGE_0P20_PS", "BRIDGE_0P50_PS", "NO_STABLE_STATE_UNLIMITED"]
    sens["policy"] = pd.Categorical(sens["policy"], categories=orderp, ordered=True)
    sens = sens.sort_values("policy")
    src = source / "Fig8_CN_order_sensitivity.csv"
    sens.to_csv(src, index=False)
    fig, ax = plt.subplots(figsize=(8.0, 4.5), constrained_layout=True)
    ax.plot(np.arange(len(sens)), sens["fraction"] * 100, marker="o")
    ax.axhline(50, linewidth=1, linestyle="--")
    ax.set_xticks(np.arange(len(sens)), ["0.02", "0.05", "0.10", "0.20", "0.50", "Unlimited"])
    ax.set_xlabel("NO_STABLE_RUN bridge policy (ps)")
    ax.set_ylabel("Direction-consistent CN6/CN7 ordering (%)")
    ax.set_title("CN6-to-CN7 toward TP is a modest statistical tendency")
    ax.set_ylim(45, 65)
    p = _save_png(fig, root, "Fig8_CN_order_sensitivity", dpi)
    made.append(p)
    specs.append(_write_figure_manifest(
        manifest_dir,
        "Fig8_CN_order_sensitivity",
        p,
        ["source_tables/Fig8_CN_order_sensitivity.csv"],
        "CN6/CN7 direction ordering across non-O/TP Fe-C coordination macroepisode bridge sensitivities; values near 56-57% indicate a tendency, not a required sequence.",
        "mechanism",
        "Line chart of direction-consistent ordering fraction across bridge policies.",
    ))

    captions = {spec["figure_id"]: spec["caption"] for spec in specs}
    (root / "CAPTIONS.md").write_text("\n\n".join(f"## {k}\n\n{v}" for k, v in captions.items()) + "\n", encoding="utf-8")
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
        "software": f"FeC-Path {VERSION}",
        "figure_policy": "summary-table-only; no classifier or event recomputation in plotting layer",
        "output_format_policy": "png-only",
        "dpi_png": int(dpi),
        "figures": [
            {"file": str(p.relative_to(root)), "sha256": sha256_file(p), "size_bytes": p.stat().st_size}
            for p in sorted(made)
        ],
        "source_tables": [
            {"file": str(p.relative_to(root)), "sha256": sha256_file(p), "size_bytes": p.stat().st_size}
            for p in sorted(source.glob("*.csv"))
        ],
        "figure_manifests": [
            {"file": str(p.relative_to(root)), "sha256": sha256_file(p), "size_bytes": p.stat().st_size}
            for p in sorted(manifest_dir.glob("*.json"))
        ],
    }
    write_json(root / "FIGURE_MANIFEST.json", manifest)
    return {
        "figure_dir": str(root),
        "figure_file_count": len(made),
        "source_table_count": len(list(source.glob("*.csv"))),
        "figure_manifest_count": len(list(manifest_dir.glob("*.json"))),
    }
