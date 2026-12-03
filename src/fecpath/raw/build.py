from __future__ import annotations

import concurrent.futures as cf
import time
from pathlib import Path
from typing import Any

import h5py
import pandas as pd

from .descriptors import build_raw_descriptor

SURFACES = ["Fe100", "Fe110", "Fe111", "Fe211", "Fe310"]
CASES = [(surface, f"rep{i:02d}") for surface in SURFACES for i in range(1, 7)]

# Descriptor construction uses one frozen current schema. These values are part of
# the numerical core and are protected by differential regression.
RAW_CONFIG = {
    "neighbor_ranks": 12,
    "chunk_frames": 32,
    "default_frame_dt_ps": 0.01,
}


def descriptor_complete(path: Path) -> bool:
    if not path.is_file():
        return False
    try:
        with h5py.File(path, "r") as handle:
            return bool(handle.attrs.get("complete", False))
    except OSError:
        return False


def _descriptor_tasks(project_root: Path, output_dir: Path, force: bool) -> list[dict[str, Any]]:
    tasks = []
    for surface, replicate in CASES:
        trajectory = project_root / "repeat-fin" / surface.replace("Fe", "") / f"{replicate}.xyz"
        if not trajectory.is_file():
            raise FileNotFoundError(trajectory)
        tasks.append(
            {
                "surface": surface,
                "replicate": replicate,
                "trajectory": str(trajectory),
                "project_root": str(project_root),
                "descriptor_file": str(output_dir / f"{surface}__{replicate}.h5"),
                "config": RAW_CONFIG,
                "force": bool(force),
            }
        )
    return tasks


def build_all_descriptors(
    project_root: Path,
    output_dir: Path,
    workers: int = 30,
    force: bool = True,
) -> pd.DataFrame:
    root = Path(project_root).resolve()
    output = Path(output_dir).resolve()
    output.mkdir(parents=True, exist_ok=True)

    for reference in (root / "o-o.xyz", root / "tp-o.xyz"):
        if not reference.is_file():
            raise FileNotFoundError(reference)

    tasks = _descriptor_tasks(root, output, force)
    rows = []
    worker_count = min(max(1, int(workers)), len(tasks))
    started = time.time()
    print(f"[descriptors] cases=30 workers={worker_count}", flush=True)

    with cf.ProcessPoolExecutor(max_workers=worker_count) as pool:
        futures = {pool.submit(build_raw_descriptor, task): task for task in tasks}
        for completed, future in enumerate(cf.as_completed(futures), 1):
            task = futures[future]
            try:
                result = future.result()
            except Exception as exc:
                result = {
                    "ok": False,
                    "surface": task["surface"],
                    "replicate": task["replicate"],
                    "error": f"{type(exc).__name__}: {exc}",
                    "descriptor_file": task["descriptor_file"],
                }
            rows.append(result)
            print(
                f"[descriptors] {completed:02d}/30 "
                f"{task['surface']} {task['replicate']} "
                f"ok={result.get('ok')} skipped={result.get('skipped', False)}",
                flush=True,
            )

    manifest = pd.DataFrame(rows).sort_values(["surface", "replicate"]).reset_index(drop=True)
    manifest["descriptor_exists"] = [
        Path(str(path)).is_file() for path in manifest["descriptor_file"]
    ]
    manifest["descriptor_complete"] = [
        descriptor_complete(Path(str(path))) for path in manifest["descriptor_file"]
    ]
    manifest["total_wall_seconds"] = time.time() - started
    manifest.to_csv(output.parent / "descriptor_manifest.csv", index=False)

    if (
        int(manifest["descriptor_complete"].sum()) != 30
        or int((~manifest["ok"].astype(bool)).sum()) != 0
    ):
        raise RuntimeError("Raw descriptor build did not complete 30/30 cases")
    return manifest


def validate_descriptors(descriptor_dir: Path) -> pd.DataFrame:
    rows = []
    for surface, replicate in CASES:
        path = Path(descriptor_dir) / f"{surface}__{replicate}.h5"
        row: dict[str, Any] = {
            "surface": surface,
            "replicate": replicate,
            "descriptor": str(path),
            "exists": path.is_file(),
        }
        if path.is_file():
            with h5py.File(path, "r") as handle:
                row.update(
                    {
                        "complete": bool(handle.attrs.get("complete", False)),
                        "schema": str(handle.attrs.get("descriptor_schema", "")),
                        "n_frames": int(
                            handle.attrs.get("n_frames", handle["time_ps"].shape[0])
                        ),
                        "n_carbons": int(
                            handle.attrs.get("n_c", handle["depth_layers"].shape[1])
                        ),
                        "required_datasets": all(
                            name in handle
                            for name in (
                                "time_ps",
                                "depth_layers",
                                "carbon_xyz_A",
                                "neighbor_distances_A",
                                "neighbor_fe_local_ids",
                                "carbon_global_ids",
                                "fe_global_ids",
                            )
                        ),
                        "source_trajectory": str(handle.attrs.get("trajectory", "")),
                        "raw_source_fingerprint": str(
                            handle.attrs.get("raw_source_fingerprint", "")
                        ),
                    }
                )
        rows.append(row)

    table = pd.DataFrame(rows)
    if (
        len(table) != 30
        or not table.exists.all()
        or not table.complete.fillna(False).all()
        or not table.required_datasets.fillna(False).all()
    ):
        raise RuntimeError("Fresh descriptor validation failed")
    return table
