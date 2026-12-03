from __future__ import annotations

import json
import os
import shutil
import time
from pathlib import Path
from typing import Any

import h5py
import pandas as pd

from .endpoint_graph import build_endpoint_graph
from .endpoint_population import run_endpoint_population
from .events import run_event_reanalysis
from .kinetics import run_kinetics
from .reference import run_reference_test, run_standard_test
from .registration import build_registered_coordinate_sidecars
from .sidecar import build_sidecars
from .common import CASES, write_json
from ..raw.build import build_all_descriptors, validate_descriptors


def load_config(package_root: Path) -> dict:
    data = json.loads((Path(package_root) / "config" / "defaults.json").read_text(encoding="utf-8"))
    return data["core"]


def _stage(output: Path, name: str) -> None:
    output.mkdir(parents=True, exist_ok=True)
    (output / "STAGE.txt").write_text(
        f"stage={name}\ntime={time.strftime('%Y-%m-%dT%H:%M:%S%z')}\n",
        encoding="utf-8",
    )
    print(f"[baseline] stage={name}", flush=True)


def preflight(project_root: Path, package_root: Path, allow_partial: bool = False) -> dict[str, Any]:
    root = Path(project_root).resolve()
    package = Path(package_root).resolve()
    config = load_config(package)
    rows = []
    total = 0
    for surface, replicate in CASES:
        raw = root / "repeat-fin" / surface.replace("Fe", "") / f"{replicate}.xyz"
        size = raw.stat().st_size if raw.is_file() else 0
        total += size
        rows.append({
            "surface": surface,
            "replicate": replicate,
            "raw_trajectory": str(raw),
            "raw_exists": raw.is_file(),
            "raw_size_bytes": size,
        })
    audit = pd.DataFrame(rows)
    reference = run_reference_test(root, package, config)
    disk = shutil.disk_usage(root)
    raw_cases = int(audit.raw_exists.sum())
    minimum_free = max(
        int(1 * 1024**3) if allow_partial else int(50 * 1024**3),
        int(total * 0.35),
    )
    if allow_partial:
        complete = raw_cases >= 1
    else:
        complete = bool(len(audit) == 30 and audit.raw_exists.all())
    payload = {
        "preflight_pass": bool(
            complete
            and reference["passed"]
            and disk.free >= minimum_free
        ),
        "mode": "full" if raw_cases == 30 else ("partial" if allow_partial else "incomplete"),
        "expected_cases": 30,
        "project_root": str(root),
        "raw_cases": raw_cases,
        "raw_total_bytes": int(total),
        "disk_free_bytes": int(disk.free),
        "minimum_recommended_free_bytes": int(minimum_free),
        "reference_test": reference["payload"],
        "previous_descriptor_used": False,
        "previous_event_core_used": False,
        "previous_motif_labels_used": False,
        "input_policy": "fresh_raw_XYZ_rebuild_only",
    }
    return {"payload": payload, "audit": audit}


def execute(
    project_root: Path,
    output_root: Path,
    package_root: Path,
    workers: int = 30,
) -> int:
    root = Path(project_root).resolve()
    output = Path(output_root).resolve()
    package = Path(package_root).resolve()
    config = load_config(package)
    descriptor_root = output / "01_fresh_descriptors"
    descriptor_dir = descriptor_root / "descriptors"
    registration_root = output / "02_registration_and_depth"
    registered_coordinate_dir = registration_root / "registered_coordinate_sidecars"
    calibration_root = output / "03_reference_calibration"
    endpoint_root = output / "04_endpoint_core"
    sidecar_dir = endpoint_root / "sidecars"
    endpoint_graph_dir = output / "05_direct_endpoint_graph"
    event_root = output / "06_gateway_chronology"
    kinetics_root = output / "07_carburization_kinetics"
    statistics_root = output / "08_statistics"
    log = output / "baseline_internal.log"
    started = time.time()

    try:
        _stage(output, "RAW_INPUT_AND_REFERENCE_PREFLIGHT")
        pre = preflight(root, package)
        audit_root = output / "00_input_audit"
        audit_root.mkdir(parents=True, exist_ok=True)
        pre["audit"].to_csv(audit_root / "raw_input_inventory.csv", index=False)
        write_json(audit_root / "preflight.json", pre["payload"])
        reference = run_reference_test(root, package, config, calibration_root)
        if not pre["payload"]["preflight_pass"] or not reference["passed"]:
            raise RuntimeError("baseline preflight failed")

        _stage(output, "FRESH_DESCRIPTOR_REBUILD_FROM_30_RAW_XYZ")
        descriptor_dir.mkdir(parents=True, exist_ok=True)
        build_all_descriptors(root, descriptor_dir, workers=workers, force=True)
        validation = validate_descriptors(descriptor_dir)
        validation.to_csv(descriptor_root / "fresh_descriptor_validation.csv", index=False)

        _stage(output, "FRESH_REGISTERED_COORDINATE_SIDECARS")
        registration_manifest = build_registered_coordinate_sidecars(
            descriptor_dir,
            registered_coordinate_dir,
            package,
            workers=workers,
        )
        (registration_root / "REGISTRATION_POLICY.txt").write_text(
            "Compact registered-coordinate layer H5 sidecars contain only registered/unwrapped carbon "
            "coordinates and lattice-fit quality. No prior event or motif labels "
            "are generated or consumed.\n",
            encoding="utf-8",
        )

        _stage(output, "CARBURIZATION_KINETICS")
        kinetics = run_kinetics(descriptor_dir, kinetics_root, config, workers=workers)

        _stage(output, "Q4_TOPOLOGY_CORE_CAP_SIDECARS_FROM_RAW_XYZ")
        sidecar_manifest = build_sidecars(
            root, package, descriptor_dir, sidecar_dir, config, workers=workers
        )
        calibration = json.loads((sidecar_dir / "calibration.json").read_text(encoding="utf-8"))

        _stage(output, "STABLE_ENDPOINT_CORE_GRAPH")
        graph_manifest = build_endpoint_graph(
            sidecar_dir, endpoint_graph_dir, calibration, config, workers=workers
        )
        endpoint_population = run_endpoint_population(
            descriptor_dir, sidecar_dir, endpoint_graph_dir, endpoint_root,
            config, workers=workers,
        )

        _stage(output, "DIRECT_ENDPOINT_EVENTS_AND_DYNAMIC_GATEWAY")
        events = run_event_reanalysis(
            descriptor_dir, sidecar_dir, endpoint_graph_dir, registered_coordinate_dir,
            event_root, config, workers=workers,
        )

        standard = {"status": "not_available"}
        standard_dir = root / "reference_structures"
        if standard_dir.is_dir() and any(standard_dir.glob("*.xyz")):
            _stage(output, "STANDARD_CARBIDE_CALIBRATION_AUDIT")
            standard = run_standard_test(
                standard_dir, root, package, config,
                calibration_root / "standard_structure_audit",
            )
            standard["status"] = "complete"

        _stage(output, "STATISTICS")
        statistics_root.mkdir(parents=True, exist_ok=True)
        for source in [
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
        ]:
            if source.is_file():
                shutil.copy2(source, statistics_root / source.name)
        _stage(output, "FINAL_AUDIT")
        status = {
            "product": "FeC-Path numerical baseline",
            "software_status": "PASS",
            "scientific_status": (
                "STANDARD_CALIBRATION_COMPLETE_REPRESENTATIVE_REVIEW_REQUIRED"
                if calibration["standard_calibration_complete"]
                else "PATH_ENDPOINT_FALLBACK_STANDARD_STRUCTURES_REQUIRED_BEFORE_FREEZE"
            ),
            "fresh_descriptor_rebuild": True,
            "fresh_registered_coordinate_sidecars": True,
            "successful_registered_coordinate_cases": int(registration_manifest.ok.sum()),
            "fresh_Q4_topology_sidecars": True,
            "previous_descriptor_used": False,
            "previous_event_core_used": False,
            "previous_motif_labels_used": False,
            "legacy_site_catalog_event_gate": False,
            "q4_TP_candidate_max": calibration["q4_tp_candidate_max"],
            "q4_O_candidate_min": calibration["q4_o_candidate_min"],
            "OTHER_6C_interval": "0.50<Q4<0.58_or_template_confirmation_failed",
            "calibration_status": calibration["calibration_status"],
            "standard_calibration_complete": calibration["standard_calibration_complete"],
            "successful_kinetics_cases": kinetics["successful_cases"],
            "successful_sidecar_cases": int(sidecar_manifest.ok.sum()),
            "successful_endpoint_graph_cases": int(graph_manifest.ok.sum()),
            "successful_endpoint_population_cases": endpoint_population["successful_cases"],
            "successful_event_cases": events["successful_cases"],
            "all_depth_event_count": events["event_count"],
            "direct_O_to_O_all_depth_count": events["direct_O_to_O_all_depth_count"],
            "dominance_robust_subsurface_gateway_count": events["dominance_robust_gateway_count"],
            "static_structure_is_dynamic_gateway_event": False,
            "elapsed_seconds": time.time() - started,
        }
        (output / "FINAL_STATUS.txt").write_text(
            "\n".join(f"{key}={value}" for key, value in status.items()) + "\n",
            encoding="utf-8",
        )
        write_json(output / "RUN_MANIFEST.json", {
            "status": status,
            "config": config,
            "inputs": {
                "project_root": str(root),
                "descriptor_dir": str(descriptor_dir),
                "registered_coordinate_dir": str(registered_coordinate_dir),
                "sidecar_dir": str(sidecar_dir),
                "endpoint_graph_dir": str(endpoint_graph_dir),
            },
            "calibration": calibration,
            "standard_test": standard,
        })
        report = f"""# FeC-Path numerical baseline report

## Fixed scientific criteria

- TP candidate: Q4 ≤ 0.50 plus positive TP topology confirmation.
- O candidate: Q4 ≥ 0.58 plus positive O topology confirmation.
- 0.50 < Q4 < 0.58, or failed/ambiguous topology confirmation: OTHER_6C.
- O/TP is assigned only to residence-stable six-Fe endpoint cores.
- Path frames are not forced into an O/TP sequence.
- Shell CN is geometric rank-gap evidence only in the final mechanism model.
- Fe identity, including pre-existing source-nearest7 context versus true addition, is interpreted independently downstream.

## Calibration status

**{calibration["calibration_status"]}**

Standard structures complete: **{calibration["standard_calibration_complete"]}**.

## Freeze decision

This stage supplies the audited numerical baseline. Final scientific acceptance is decided only by the integrated frozen-reference audit.
"""
        (output / "ACCEPTANCE_REPORT.md").write_text(report, encoding="utf-8")
        return 0
    except Exception as exc:
        write_json(output / "PIPELINE_ERROR.json", {
            "error": f"{type(exc).__name__}: {exc}",
            "stage": (output / "STAGE.txt").read_text(encoding="utf-8") if (output / "STAGE.txt").exists() else "unknown",
        })
        raise
