from __future__ import annotations

from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd

from .project import existing_cases
from .provenance import write_json
from .raw.build import RAW_CONFIG
from .raw.descriptors import build_raw_descriptor
from .raw.xyz import iter_xyz

DEMO_DIRNAME = "01_demo_descriptors"


def _top_reference(first, n_fe: int) -> np.ndarray:
    """Top Fe fraction by z at the first frame, fixed for the whole case."""
    fe = np.flatnonzero(first.symbols == "Fe")
    count = max(8, int(round(0.07 * n_fe)))
    order = np.argsort(first.positions[fe, 2])
    return np.sort(fe[order[-count:]])


def _surface_profile(
    path: Path,
    top_ids: np.ndarray,
    n_frames: int,
) -> np.ndarray:
    values: list[float] = []
    for frame in iter_xyz(path):
        values.append(float(np.median(frame.positions[top_ids, 2])))
    if len(values) != n_frames:
        raise RuntimeError(f"frame count changed between descriptor and XYZ: {len(values)} vs {n_frames}")
    return np.asarray(values, dtype=float)


def run_demo(
    project_root: Path,
    output: Path,
    workers: int = 1,
) -> dict[str, Any]:
    """Partial/single-case analysis.

    This is deliberately a descriptive, per-case analysis: no 30-case
    calibration, event detection, cross-case statistics, or paper package.
    It does not generate publication figures; original figures from the
    30-case release are shipped separately as static references.
    """
    project = Path(project_root).resolve()
    out = Path(output).resolve()
    out.mkdir(parents=True, exist_ok=True)
    (out / "results").mkdir(exist_ok=True)
    descriptor_dir = out / DEMO_DIRNAME
    descriptor_dir.mkdir(exist_ok=True)

    cases = existing_cases(project)
    if not cases:
        raise RuntimeError(f"No trajectory cases found under {project / 'repeat-fin'}")

    summaries: list[dict[str, Any]] = []
    detail_frames: list[pd.DataFrame] = []

    for case in cases:
        surface = case["surface"]
        replicate = case["replicate"]
        trajectory = Path(case["trajectory"])
        descriptor_file = descriptor_dir / f"{surface}__{replicate}.h5"
        task = {
            "surface": surface,
            "replicate": replicate,
            "trajectory": str(trajectory),
            "project_root": str(project),
            "descriptor_file": str(descriptor_file),
            "config": RAW_CONFIG,
            "force": True,
        }
        build_raw_descriptor(task)

        with h5py.File(descriptor_file, "r") as h5:
            n_frames = int(h5.attrs["n_frames"])
            n_atoms = int(h5.attrs["n_atoms"])
            n_fe = int(h5.attrs["n_fe"])
            n_c = int(h5.attrs["n_c"])
            time_ps = h5["time_ps"][:].astype(float)
            carbon_xyz = h5["carbon_xyz_A"][:].astype(float)
            distances = h5["neighbor_distances_A"][:].astype(float)
            scores = h5["geometry_signed"][:].astype(float)
            margins = h5["geometry_margin"][:].astype(float)

        first = next(iter_xyz(trajectory))
        top_ids = _top_reference(first, n_fe)
        surface_z = _surface_profile(trajectory, top_ids, n_frames)

        depth_a = surface_z[:, None] - carbon_xyz[:, :, 2]
        nearest_fe = distances[:, :, 0]
        vertical_displacement = np.zeros_like(depth_a, dtype=float)
        if n_frames > 1:
            vertical_displacement[1:] = np.abs(np.diff(carbon_xyz[:, :, 2], axis=0))

        summary = {
            "surface": surface,
            "replicate": replicate,
            "n_frames": n_frames,
            "n_atoms": n_atoms,
            "n_fe": n_fe,
            "n_c": n_c,
            "time_start_ps": float(time_ps[0]),
            "time_end_ps": float(time_ps[-1]),
            "surface_reference_fe": int(len(top_ids)),
            "surface_z_A_p50": float(np.median(surface_z)),
            "depth_A_p05": float(np.percentile(depth_a, 5)),
            "depth_A_p50": float(np.percentile(depth_a, 50)),
            "depth_A_p95": float(np.percentile(depth_a, 95)),
            "nearest_fe_A_min": float(np.min(nearest_fe)),
            "nearest_fe_A_p50": float(np.percentile(nearest_fe, 50)),
            "nearest_fe_A_p95": float(np.percentile(nearest_fe, 95)),
            "geometry_signed_p05": float(np.percentile(scores, 5)),
            "geometry_signed_p50": float(np.percentile(scores, 50)),
            "geometry_signed_p95": float(np.percentile(scores, 95)),
            "subsurface_fraction_mean": float((depth_a > 0.0).mean()),
            "mobile_fraction_mean": float((vertical_displacement > 0.20).mean()),
        }
        summaries.append(summary)

        if n_frames * n_c <= 200_000:
            frame_index = np.repeat(np.arange(n_frames), n_c)
            carbon_index = np.tile(np.arange(n_c), n_frames)
            detail_frames.append(
                pd.DataFrame(
                    {
                        "surface": surface,
                        "replicate": replicate,
                        "frame": frame_index,
                        "time_ps_relative": time_ps[frame_index],
                        "carbon_index": carbon_index,
                        "depth_A": depth_a.reshape(-1),
                        "nearest_fe_A": nearest_fe.reshape(-1),
                        "geometry_signed": scores.reshape(-1),
                        "geometry_margin": margins.reshape(-1),
                    }
                )
            )

    summary_table = pd.DataFrame(summaries).sort_values(["surface", "replicate"])
    summary_table.to_csv(out / "results" / "CASE_SUMMARY.csv", index=False)

    detail_table = out / "results" / "CARBON_FRAME_TABLE.csv"
    detail_table_written = bool(
        detail_frames and sum(len(frame) for frame in detail_frames) <= 500_000
    )
    if detail_table_written:
        pd.concat(detail_frames, ignore_index=True).to_csv(detail_table, index=False)

    def rel(path: Path | str) -> str:
        return str(Path(path).resolve().relative_to(out))

    report = {
        "mode": "partial_demo",
        "scientific_release": False,
        "release_gate": "DEMO_ONLY_NOT_A_SCIENTIFIC_RELEASE",
        "output_root": str(out),
        "paths_relative_to_output_root": True,
        "expected_cases": 30,
        "n_cases": len(cases),
        "cases": [
            {"surface": c["surface"], "replicate": c["replicate"]} for c in cases
        ],
        "surface_reference": (
            "top 7% Fe atoms by z at the first frame of each input, fixed for that case"
        ),
        "time_axis": (
            "relative to the first frame of each input; the XYZ comment carries no absolute time"
        ),
        "outputs": {
            "case_summary": rel(out / "results" / "CASE_SUMMARY.csv"),
            "carbon_frame_table": rel(detail_table) if detail_table_written else None,
            "descriptors": rel(descriptor_dir),
        },
        "limitations": [
            "This is a descriptive per-case demo, not the 30-case scientific release.",
            "No endpoint calibration, event detection, cross-case statistics, Fe-neighbor identity assignment, or paper package is produced.",
            "No publication figures are generated; static reference figures from the 30-case release are shipped separately under examples/reference_figures/.",
            "Time is relative to the excerpt start, not the absolute production time.",
            "Depth uses a top-Fe reference selected at the first frame of this input; it is not the production fixed reference.",
        ],
    }
    write_json(out / "DEMO_REPORT.json", report)
    write_json(
        out / "STATUS.json",
        {
            "status": "DEMO_PARTIAL_COMPLETE",
            "mode": "partial_demo",
            "n_cases": len(cases),
            "expected_cases": 30,
            "scientific_release": False,
            "release_gate": "DEMO_ONLY_NOT_A_SCIENTIFIC_RELEASE",
        },
    )
    return report
