from __future__ import annotations

import json
import shutil
import time
from pathlib import Path
from typing import Any

import h5py
import pandas as pd

from .endpoint_graph import build_endpoint_graph
from .endpoint_population import run_endpoint_population
from .events import run_event_reanalysis
from .baseline import load_config
from .reference import run_reference_test, run_standard_test
from .registration import validate_registered_coordinate_sidecars
from .sidecar import build_sidecars
from .common import CASES, write_json


REQUIRED_STANDARD_FILES = (
    "epsilon_Fe2C.xyz",
    "theta_Fe3C.xyz",
    "chi_Fe5C2.xyz",
    "hexagonal_Fe7C3.xyz",
    "orthorhombic_Fe7C3.xyz",
)


def _stage(output: Path, name: str) -> None:
    output.mkdir(parents=True, exist_ok=True)
    (output / "STAGE.txt").write_text(
        f"stage={name}\ntime={time.strftime('%Y-%m-%dT%H:%M:%S%z')}\n",
        encoding="utf-8",
    )
    print(f"[calibrated baseline RESUME] stage={name}", flush=True)


def validate_calibrated_prerequisites(
    project_root: Path,
    output: Path,
) -> dict[str, Any]:
    root = Path(project_root).resolve()
    output = Path(output).resolve()
    descriptor_dir = output / "01_fresh_descriptors" / "descriptors"
    registered_dir = (
        output / "02_registration_and_depth"
        / "registered_coordinate_sidecars"
    )
    kinetics_dir = output / "07_carburization_kinetics"
    standards_dir = root / "reference_structures"

    descriptor_rows = []
    for surface, replicate in CASES:
        path = descriptor_dir / f"{surface}__{replicate}.h5"
        complete = False
        frames = 0
        carbons = 0
        error = ""
        try:
            with h5py.File(path, "r") as source:
                complete = bool(source.attrs.get("complete", False))
                frames = int(len(source["time_ps"]))
                carbons = int(source["depth_layers"].shape[1])
        except Exception as exc:
            error = f"{type(exc).__name__}: {exc}"
        descriptor_rows.append({
            "surface": surface,
            "replicate": replicate,
            "descriptor": str(path),
            "complete": complete,
            "frames": frames,
            "carbons": carbons,
            "error": error,
        })
    descriptor_table = pd.DataFrame(descriptor_rows)

    registration_table = validate_registered_coordinate_sidecars(
        registered_dir
    )
    kinetics_file = kinetics_dir / "kinetics_summary_by_replicate.csv"
    kinetics_rows = 0
    if kinetics_file.is_file():
        kinetics_rows = int(len(pd.read_csv(kinetics_file)))

    standard_presence = {
        name: (standards_dir / name).is_file()
        for name in REQUIRED_STANDARD_FILES
    }
    payload = {
        "descriptor_cases_complete": int(
            descriptor_table.complete.astype(bool).sum()
        ),
        "registered_coordinate_cases_complete": int(
            registration_table.complete.astype(bool).sum()
        ),
        "kinetics_replicate_rows": kinetics_rows,
        "required_standard_files": standard_presence,
        "standard_files_complete": bool(all(standard_presence.values())),
        "descriptor_dir": str(descriptor_dir),
        "registered_coordinate_dir": str(registered_dir),
        "kinetics_dir": str(kinetics_dir),
        "standards_dir": str(standards_dir),
    }
    payload["resume_prerequisites_pass"] = bool(
        payload["descriptor_cases_complete"] == 30
        and payload["registered_coordinate_cases_complete"] == 30
        and kinetics_rows == 30
        and payload["standard_files_complete"]
    )

    audit = output / "00_input_audit"
    audit.mkdir(parents=True, exist_ok=True)
    descriptor_table.to_csv(
        audit / "calibrated_descriptor_validation.csv", index=False
    )
    registration_table.to_csv(
        audit / "calibrated_registered_coordinate_validation.csv",
        index=False,
    )
    write_json(audit / "calibrated_resume_prerequisites.json", payload)
    return payload


def run_calibrated_analysis(
    project_root: Path,
    output_root: Path,
    package_root: Path,
    workers: int = 30,
) -> int:
    root = Path(project_root).resolve()
    output = Path(output_root).resolve()
    package = Path(package_root).resolve()
    config = load_config(package)
    started = time.time()

    for stale_name in (
        "PIPELINE_ERROR.json",
        "FINAL_STATUS.txt",
        "RUN_MANIFEST.json",
        "ACCEPTANCE_REPORT.md",
    ):
        stale = output / stale_name
        if stale.exists():
            stale.unlink()

    prerequisites = validate_calibrated_prerequisites(root, output)
    if not prerequisites["resume_prerequisites_pass"]:
        raise RuntimeError(
            "calibrated baseline prerequisites failed. Required: 30 fresh descriptors, "
            "30 compact registered-coordinate sidecars, 30 kinetics rows, "
            "and all five prepared standard-carbide XYZ files."
        )

    descriptor_dir = Path(prerequisites["descriptor_dir"])
    registered_coordinate_dir = Path(
        prerequisites["registered_coordinate_dir"]
    )
    kinetics_root = Path(prerequisites["kinetics_dir"])
    calibration_root = output / "03_reference_calibration"
    endpoint_root = output / "04_endpoint_core"
    sidecar_dir = endpoint_root / "sidecars"
    endpoint_graph_dir = output / "05_direct_endpoint_graph"
    event_root = output / "06_gateway_chronology"
    statistics_root = output / "08_statistics"

    for path in (
        endpoint_root,
        endpoint_graph_dir,
        event_root,
        statistics_root,
        output / "10_representative_snapshots",
        output / "11_paper_figures",
        output / "12_source_data",
    ):
        if path.exists():
            shutil.rmtree(path)

    _stage(output, "STANDARD_STRUCTURE_CALIBRATION_GATE")
    reference = run_reference_test(
        root, package, config, calibration_root
    )
    if not reference["passed"]:
        raise RuntimeError("Reference path test failed")

    standard = run_standard_test(
        root / "reference_structures",
        root,
        package,
        config,
        calibration_root / "standard_structure_audit",
    )
    if not bool(standard["all_specified_labels_correct"]):
        raise RuntimeError("Standard carbide labels are not all correct")
    if bool(standard["dynamic_gateway_event_from_static_structures"]):
        raise RuntimeError("A static standard structure was labelled dynamic CN7")

    calibration = reference["calibration"]
    if not bool(calibration["standard_calibration_complete"]):
        raise RuntimeError(
            "Calibration did not recognize all required standard families"
        )

    _stage(output, "STANDARD_CALIBRATED_Q4_TOPOLOGY_SIDECARS")
    sidecar_manifest = build_sidecars(
        root,
        package,
        descriptor_dir,
        sidecar_dir,
        config,
        workers=workers,
    )
    calibration = json.loads(
        (sidecar_dir / "calibration.json").read_text(encoding="utf-8")
    )
    if not bool(calibration["standard_calibration_complete"]):
        raise RuntimeError(
            "Production sidecars were not built with complete standard calibration"
        )

    _stage(output, "STANDARD_CALIBRATED_STABLE_ENDPOINT_GRAPH")
    graph_manifest = build_endpoint_graph(
        sidecar_dir,
        endpoint_graph_dir,
        calibration,
        config,
        workers=workers,
    )
    endpoint_population = run_endpoint_population(
        descriptor_dir,
        sidecar_dir,
        endpoint_graph_dir,
        endpoint_root,
        config,
        workers=workers,
    )

    _stage(
        output,
        "REGISTRATION_QUALIFIED_TRANSPORT_AND_DYNAMIC_GATEWAY",
    )
    events = run_event_reanalysis(
        descriptor_dir,
        sidecar_dir,
        endpoint_graph_dir,
        registered_coordinate_dir,
        event_root,
        config,
        workers=workers,
    )

    _stage(output, "STATISTICS")
    statistics_root.mkdir(parents=True, exist_ok=True)
    for source in (
        kinetics_root / "facet_kinetic_ranking.csv",
        kinetics_root / "threshold_dependent_ranking.csv",
        kinetics_root / "pairwise_facet_tests.csv",
        kinetics_root / "kinetics_summary_by_surface.csv",
        kinetics_root / "first_passage_summary_by_surface.csv",
        endpoint_root / "endpoint_population_by_surface.csv",
        endpoint_graph_dir / "endpoint_graph_manifest.csv",
        event_root / "event_summary_by_replicate.csv",
        event_root / "event_summary_by_surface.csv",
        event_root / "gateway_cross_table_by_surface.csv",
        event_root / "transport_detection_funnel_by_surface.csv",
        event_root / "transport_registration_sensitivity_by_surface.csv",
    ):
        if source.is_file():
            shutil.copy2(source, statistics_root / source.name)
    _stage(output, "FINAL_AUDIT")
    status = {
        "product": (
            "FeC-Path calibrated numerical layer"
        ),
        "software_status": "PASS",
        "scientific_status": (
            "STANDARD_CALIBRATION_AND_REGISTRATION_GATE_PASS"
        ),
        "resumed_existing_BASELINE_run": True,
        "fresh_descriptor_rebuild_preserved": True,
        "registered_coordinate_sidecars_preserved": True,
        "kinetics_preserved": True,
        "fresh_standard_calibrated_Q4_topology_sidecars": True,
        "standard_calibration_complete": True,
        "standard_structure_labels_correct": True,
        "static_standard_dynamic_gateway_event": False,
        "transport_registration_gate": True,
        "endpoint_fit_ok_fraction_primary": config[
            "transport_quality"
        ]["primary_endpoint_fit_ok_fraction"],
        "endpoint_fit_rms_max_A_primary": config[
            "transport_quality"
        ]["primary_endpoint_fit_rms_max_A"],
        "registered_endpoint_median_uses_fit_ok_frames_only": True,
        "path_fit_quality_is_transport_gate": False,
        "legacy_site_catalog_event_gate": False,
        "successful_sidecar_cases": int(sidecar_manifest.ok.sum()),
        "successful_endpoint_graph_cases": int(graph_manifest.ok.sum()),
        "successful_endpoint_population_cases": endpoint_population[
            "successful_cases"
        ],
        "successful_event_cases": events["successful_cases"],
        "all_depth_event_count": events["event_count"],
        "direct_O_to_O_all_depth_count": events[
            "direct_O_to_O_all_depth_count"
        ],
        "subsurface_unique_committed_event_count": events[
            "subsurface_unique_committed_event_count"
        ],
        "dominance_robust_subsurface_gateway_count": events[
            "dominance_robust_gateway_count"
        ],
        "elapsed_seconds_calibrated": time.time() - started,
    }
    (output / "FINAL_STATUS.txt").write_text(
        "\n".join(f"{key}={value}" for key, value in status.items()) + "\n",
        encoding="utf-8",
    )
    write_json(
        output / "RUN_MANIFEST.json",
        {
            "status": status,
            "config": config,
            "inputs": {
                "project_root": str(root),
                "descriptor_dir": str(descriptor_dir),
                "registered_coordinate_dir": str(
                    registered_coordinate_dir
                ),
                "kinetics_root": str(kinetics_root),
                "sidecar_dir": str(sidecar_dir),
                "endpoint_graph_dir": str(endpoint_graph_dir),
            },
            "calibration": calibration,
            "standard_test": standard,
            "resume_prerequisites": prerequisites,
        },
    )
    (output / "ACCEPTANCE_REPORT.md").write_text(
        f"""# FeC-Path calibrated numerical layer

## Standard structures

- Structures: {standard["structures"]}
- Carbon environments: {standard["carbon_environments"]}
- All specified labels correct: {standard["all_specified_labels_correct"]}
- Static structures labelled dynamic CN7:
  {standard["dynamic_gateway_event_from_static_structures"]}

## Transport-quality correction

A transport event now requires both stable endpoints to satisfy:

- local-fit valid-frame fraction ≥
  {config["transport_quality"]["primary_endpoint_fit_ok_fraction"]:.2f};
- median local-fit RMS ≤
  {config["transport_quality"]["primary_endpoint_fit_rms_max_A"]:.2f} Å;
- at least
  {config["transport_quality"]["minimum_valid_endpoint_frames"]}
  valid endpoint frames.

Registered source and destination positions are calculated only from fit-valid
endpoint frames. Path-frame fit quality is reported separately and does not
invalidate a well-registered endpoint displacement.

## Freeze boundary

Software and standard calibration pass. Scientific freeze still requires
manual review of representative O→O, TP→TP, O↔TP and CN5/CN6/CN7 structures.
""",
        encoding="utf-8",
    )
    return 0
