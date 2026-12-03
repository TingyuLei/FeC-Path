"""Strict raw-XYZ discovery and audit for the 5 x 6 production design."""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

from .xyz import iter_xyz


SURFACE_DIRECTORY = {
    "Fe100": "100", "Fe110": "110", "Fe111": "111", "Fe211": "211", "Fe310": "310",
}
REPLICATES = tuple(f"rep{i:02d}" for i in range(1, 7))
TIME_RE = re.compile(r"(?:^|\s)(?:time|Time|TIME|t)\s*[=:]\s*\"?([-+0-9.eE]+)\s*(fs|ps)?", re.I)
STEP_RE = re.compile(r"(?:^|\s)(?:step|Step|STEP|istep|i)\s*[=:]\s*([0-9]+)")


def time_ps(comment: str, frame_index: int, default_dt_ps: float = 0.01) -> float:
    match = TIME_RE.search(comment)
    if match:
        value = float(match.group(1))
        return value / 1000.0 if (match.group(2) or "ps").lower() == "fs" else value
    match = STEP_RE.search(comment)
    if match:
        return int(match.group(1)) * default_dt_ps
    return frame_index * default_dt_ps


def discover_raw_trajectories(project_root: Path, trajectory_root: Path | None = None) -> list[dict]:
    root = (trajectory_root or (project_root / "repeat-fin")).resolve()
    if not root.is_dir():
        raise FileNotFoundError(f"Raw trajectory directory is missing: {root}")
    tasks: list[dict] = []
    missing: list[str] = []
    for surface, directory in SURFACE_DIRECTORY.items():
        for replicate in REPLICATES:
            path = root / directory / f"{replicate}.xyz"
            if not path.is_file():
                missing.append(str(path))
            else:
                tasks.append({"surface": surface, "replicate": replicate, "trajectory": str(path.resolve())})
    if missing:
        raise FileNotFoundError("Raw 5x6 trajectory design is incomplete; missing:\n" + "\n".join(missing))
    if len(tasks) != 30:
        raise RuntimeError(f"RAW_PRECHECK_FAILED: expected 30 trajectories, found {len(tasks)}")
    return tasks


def audit_raw_trajectory(task: dict, default_dt_ps: float = 0.01) -> dict:
    path = Path(task["trajectory"])
    result = {"surface": task["surface"], "replicate": task["replicate"], "trajectory": str(path)}
    try:
        iterator = iter_xyz(path)
        first = next(iterator)
        second = next(iterator, None)
        n_fe = int(np.sum(first.symbols == "Fe"))
        n_c = int(np.sum(first.symbols == "C"))
        if first.lattice is None:
            raise ValueError("first frame lacks Lattice= cell; periodic Fe-neighbour identities cannot be reconstructed")
        if n_fe < 8 or n_c < 1:
            raise ValueError(f"requires at least 8 Fe and 1 C; found Fe={n_fe}, C={n_c}")
        if second is not None and not np.array_equal(first.symbols, second.symbols):
            raise ValueError("atom order/species differs between frames 0 and 1")
        t0 = time_ps(first.comment, first.index, default_dt_ps)
        t1 = time_ps(second.comment, second.index, default_dt_ps) if second is not None else np.nan
        result.update({
            "ok": True, "n_atoms": int(len(first.symbols)), "n_fe": n_fe, "n_c": n_c,
            "lattice_present": True, "pbc": " ".join("T" if x else "F" for x in first.pbc),
            "time0_ps": t0, "time1_ps": t1, "inferred_dt_ps": float(t1 - t0) if second is not None else np.nan,
            "first_comment": first.comment,
        })
    except Exception as exc:
        result.update({"ok": False, "error": f"{type(exc).__name__}: {exc}"})
    return result


def audit_raw_inputs(tasks: list[dict], default_dt_ps: float = 0.01) -> pd.DataFrame:
    table = pd.DataFrame([audit_raw_trajectory(task, default_dt_ps) for task in tasks])
    table = table.sort_values(["surface", "replicate"]).reset_index(drop=True)
    if len(table) != 30 or not bool(table["ok"].all()):
        failures = table.loc[~table["ok"], ["surface", "replicate", "trajectory", "error"]]
        raise RuntimeError("RAW_PRECHECK_FAILED:\n" + failures.to_csv(index=False))
    return table
