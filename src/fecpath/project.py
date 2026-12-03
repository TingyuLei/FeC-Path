from __future__ import annotations

import shutil
from pathlib import Path

import pandas as pd

from .core.baseline import preflight as core_preflight
from .core.common import write_json

SURFACES = ["100", "110", "111", "211", "310"]
REPLICATES = [f"rep{i:02d}" for i in range(1, 7)]


def package_root() -> Path:
    return Path(__file__).resolve().parents[2]


def _trajectory_candidates(source_root: Path, surface: str, replicate: str) -> list[Path]:
    index = int(replicate[-2:])
    return [
        source_root / surface / f"{replicate}.xyz",
        source_root / surface / f"{index:02d}.xyz",
        source_root / surface / f"{index}.xyz",
        source_root / f"Fe{surface}__{replicate}.xyz",
        source_root / f"{surface}__{replicate}.xyz",
        source_root / f"Fe{surface}_{replicate}.xyz",
    ]


def initialize_project(
    project_root: Path,
    trajectory_root: Path | None = None,
    copy_inputs: bool = False,
) -> dict:
    project = Path(project_root).resolve()
    project.mkdir(parents=True, exist_ok=True)
    repeat = project / "repeat-fin"

    for surface in SURFACES:
        (repeat / surface).mkdir(parents=True, exist_ok=True)

    standards = project / "reference_structures"
    standards.mkdir(parents=True, exist_ok=True)
    for source in sorted((package_root() / "references" / "carbides").glob("*.xyz")):
        target = standards / source.name
        if not target.exists():
            shutil.copy2(source, target)

    for source in sorted((package_root() / "references" / "pathways").glob("*.xyz")):
        target = project / source.name
        if not target.exists():
            shutil.copy2(source, target)

    linked: list[dict[str, str]] = []
    unresolved: list[str] = []
    if trajectory_root is not None:
        source_root = Path(trajectory_root).resolve()
        for surface in SURFACES:
            for replicate in REPLICATES:
                target = repeat / surface / f"{replicate}.xyz"
                if target.exists():
                    continue

                source = next(
                    (path for path in _trajectory_candidates(source_root, surface, replicate) if path.is_file()),
                    None,
                )
                if source is None:
                    unresolved.append(f"Fe{surface}/{replicate}")
                    continue

                if copy_inputs:
                    shutil.copy2(source, target)
                else:
                    try:
                        target.symlink_to(source.resolve())
                    except OSError:
                        shutil.copy2(source, target)
                linked.append({"source": str(source), "target": str(target)})

    template_rows = [
        {
            "surface": f"Fe{surface}",
            "replicate": replicate,
            "required_path": str(repeat / surface / f"{replicate}.xyz"),
        }
        for surface in SURFACES
        for replicate in REPLICATES
    ]
    pd.DataFrame(template_rows).to_csv(
        project / "TRAJECTORY_INPUT_TEMPLATE.csv",
        index=False,
    )

    result = {
        "project_root": str(project),
        "trajectory_links_or_copies_added": len(linked),
        "unresolved_trajectory_cases": unresolved,
    }
    write_json(project / "PROJECT_INITIALIZATION.json", result)
    return result


def existing_cases(project_root: Path) -> list[dict[str, str]]:
    """Return the cases that actually have a trajectory in the project."""
    project = Path(project_root).resolve()
    rows: list[dict[str, str]] = []
    for surface in SURFACES:
        for replicate in REPLICATES:
            path = project / "repeat-fin" / surface / f"{replicate}.xyz"
            if path.is_file():
                rows.append(
                    {
                        "surface": f"Fe{surface}",
                        "replicate": replicate,
                        "trajectory": str(path),
                    }
                )
    return rows


def run_preflight(project_root: Path, allow_partial: bool = False) -> dict:
    project = Path(project_root).resolve()
    initialize_project(project)
    result = core_preflight(project, package_root(), allow_partial=allow_partial)
    write_json(project / "PREFLIGHT_REPORT.json", result["payload"])
    result["audit"].to_csv(project / "PREFLIGHT_TRAJECTORIES.csv", index=False)
    return result["payload"]
