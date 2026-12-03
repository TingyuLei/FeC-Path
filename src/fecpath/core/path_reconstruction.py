from __future__ import annotations

import json
import shutil
import time
from pathlib import Path
from typing import Any

import pandas as pd

from .events import run_event_reanalysis
from .baseline import load_config
from .path_snapshots import extract_path_snapshots
from .common import write_json


EVENT_CONTEXT_COLUMNS = {
    "O_TO_O_TRANSPORT": "o_to_o_transport_count_all_depths",
    "TP_TO_TP_TRANSPORT": "tp_to_tp_transport_count_all_depths",
    "O_TO_TP_RECONSTRUCTION": "o_to_tp_reconstruction_count_all_depths",
    "TP_TO_O_RECONSTRUCTION": "tp_to_o_reconstruction_count_all_depths",
}


def _read_status(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for line in path.read_text(
        encoding="utf-8", errors="replace"
    ).splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            values[key.strip()] = value.strip()
    return values


def _context_totals(summary_path: Path) -> dict[str, int]:
    table = pd.read_csv(summary_path)
    totals = {}
    for context, column in EVENT_CONTEXT_COLUMNS.items():
        totals[context] = int(
            pd.to_numeric(
                table.get(column, 0), errors="coerce"
            ).fillna(0).sum()
        )
    return totals


def validate_path_prerequisites(
    output_root: Path,
) -> dict[str, Any]:
    output = Path(output_root).resolve()
    old_event_dir = output / "06_gateway_chronology"
    status_path = output / "FINAL_STATUS.txt"
    status = _read_status(status_path) if status_path.is_file() else {}

    required = {
        "FINAL_STATUS.txt": status_path.is_file(),
        "RUN_MANIFEST.json": (output / "RUN_MANIFEST.json").is_file(),
        "registered_coordinate_sidecars": (
            output
            / "02_registration_and_depth"
            / "registered_coordinate_sidecars"
        ).is_dir(),
        "standard_calibrated_sidecars": (
            output / "04_endpoint_core" / "sidecars"
        ).is_dir(),
        "endpoint_graph": (
            output / "05_direct_endpoint_graph"
        ).is_dir(),
        "old_event_summary": (
            old_event_dir / "event_summary_by_replicate.csv"
        ).is_file(),
    }
    old_totals = (
        _context_totals(
            old_event_dir / "event_summary_by_replicate.csv"
        )
        if required["old_event_summary"]
        else {}
    )
    payload = {
        "required_inputs": required,
        "software_status": status.get("software_status"),
        "standard_calibration_complete": status.get(
            "standard_calibration_complete"
        ),
        "successful_event_cases": status.get(
            "successful_event_cases"
        ),
        "old_event_totals": old_totals,
        "TP_TO_TP_result_to_preserve": old_totals.get(
            "TP_TO_TP_TRANSPORT"
        ),
    }
    payload["validation_pass"] = bool(
        all(required.values())
        and payload["software_status"] == "PASS"
        and str(
            payload["standard_calibration_complete"]
        ).lower() == "true"
        and str(payload["successful_event_cases"]) == "30"
        and old_totals.get("TP_TO_TP_TRANSPORT") == 0
    )
    return payload


def _destination_core_audit(event_file: Path) -> dict[str, Any]:
    events = pd.read_csv(event_file, low_memory=False)
    reconstruction = events[
        events.event_kind == "COORDINATION_RECONSTRUCTION"
    ].copy()
    destination_counts = (
        reconstruction.destination_core_local_ids.fillna("")
        .astype(str)
        .map(
            lambda value: len(
                [token for token in value.split(";") if token.strip()]
            )
        )
    )
    path_semantics = (
        events.gateway_window_semantics.fillna("").astype(str)
        == "INTER_ENDPOINT_PATH_ONLY"
    )
    changed = (
        events.gateway_label_changed_from_padded.fillna(False)
        .astype(bool)
    )
    return {
        "event_count": int(len(events)),
        "reconstruction_event_count": int(len(reconstruction)),
        "reconstruction_events_with_six_destination_core_Fe": int(
            (destination_counts == 6).sum()
        ),
        "all_reconstruction_destination_cores_complete": bool(
            len(reconstruction)
            and (destination_counts == 6).all()
        ),
        "events_with_path_only_gateway_semantics": int(
            path_semantics.sum()
        ),
        "all_events_use_path_only_gateway_semantics": bool(
            len(events) and path_semantics.all()
        ),
        "events_gateway_label_changed_from_padded": int(
            changed.sum()
        ),
        "event_table": str(event_file.resolve()),
    }


def run_path_reconstruction(
    output_root: Path,
    package_root: Path,
    workers: int = 30,
) -> dict[str, Any]:
    output = Path(output_root).resolve()
    package = Path(package_root).resolve()
    config = load_config(package)
    prerequisites = validate_path_prerequisites(output)
    if not prerequisites["validation_pass"]:
        raise RuntimeError(
            "path-reconstruction layer prerequisites failed. A completed standard-calibrated "
            "calibrated baseline result with TP_TO_TP=0 is required."
        )

    manifest = json.loads(
        (output / "RUN_MANIFEST.json").read_text(encoding="utf-8")
    )
    descriptor_dir = Path(manifest["inputs"]["descriptor_dir"])
    registered_dir = Path(
        manifest["inputs"]["registered_coordinate_dir"]
    )
    sidecar_dir = Path(manifest["inputs"]["sidecar_dir"])
    endpoint_graph_dir = Path(
        manifest["inputs"]["endpoint_graph_dir"]
    )

    new_event_dir = (
        output / "06_path_reconstruction"
    )
    new_statistics_dir = (
        output / "08_path_statistics"
    )
    for directory in (
        new_event_dir,
        new_statistics_dir,
        output / "10_representative_path_snapshots",
    ):
        if directory.exists():
            shutil.rmtree(directory)

    started = time.time()
    result = run_event_reanalysis(
        descriptor_dir,
        sidecar_dir,
        endpoint_graph_dir,
        registered_dir,
        new_event_dir,
        config,
        workers=workers,
    )

    new_totals = _context_totals(
        new_event_dir / "event_summary_by_replicate.csv"
    )
    old_totals = prerequisites["old_event_totals"]
    event_counts_preserved = bool(new_totals == old_totals)
    if not event_counts_preserved:
        raise RuntimeError(
            "path-reconstruction layer changed event counts. Only gateway chronology and "
            "destination-core metadata were allowed to change. "
            f"old={old_totals}, new={new_totals}"
        )
    if new_totals["TP_TO_TP_TRANSPORT"] != 0:
        raise RuntimeError(
            "TP_TO_TP result changed; path-reconstruction layer must preserve zero."
        )

    event_file = (
        new_event_dir
        / "path_gateway_destination_core_events.csv.gz"
    )
    core_audit = _destination_core_audit(event_file)
    if not core_audit[
        "all_reconstruction_destination_cores_complete"
    ]:
        raise RuntimeError(
            "Not all reconstruction events contain a six-Fe destination core."
        )
    if not core_audit[
        "all_events_use_path_only_gateway_semantics"
    ]:
        raise RuntimeError(
            "Not all events use path-only gateway semantics."
        )

    snapshot_result = extract_path_snapshots(
        output, config
    )
    if not snapshot_result["coverage_pass"]:
        raise RuntimeError(
            "path-reconstruction layer snapshot/core coverage audit failed."
        )

    new_statistics_dir.mkdir(parents=True, exist_ok=True)
    for source in (
        new_event_dir / "event_summary_by_replicate.csv",
        new_event_dir / "event_summary_by_surface.csv",
        new_event_dir / "gateway_cross_table_by_surface.csv",
        new_event_dir / "gateway_persistence_distribution.csv",
        new_event_dir / "gateway_sequence_audit.csv",
        new_event_dir / "representative_event_candidates.csv",
        new_event_dir / "transport_detection_funnel_by_replicate.csv",
        new_event_dir / "transport_detection_funnel_by_surface.csv",
        new_event_dir / "transport_registration_sensitivity_by_replicate.csv",
        new_event_dir / "transport_registration_sensitivity_by_surface.csv",
    ):
        if source.is_file():
            shutil.copy2(source, new_statistics_dir / source.name)

    comparison_rows = []
    for context in EVENT_CONTEXT_COLUMNS:
        comparison_rows.append({
            "event_context": context,
            "old_calibrated baseline_count": old_totals[context],
            "new_path-reconstruction layer_count": new_totals[context],
            "count_preserved": (
                old_totals[context] == new_totals[context]
            ),
        })
    comparison = pd.DataFrame(comparison_rows)
    comparison.to_csv(
        new_statistics_dir / "event_count_preservation_audit.csv",
        index=False,
    )

    status = {
        "product": (
            "FeC-Path path-reconstruction layer"
        ),
        "software_status": "PASS",
        "event_counts_preserved": event_counts_preserved,
        "TP_TO_TP_result_preserved": True,
        "TP_TO_TP_transport_count_all_depths": 0,
        "descriptor_recomputed": False,
        "registration_recomputed": False,
        "kinetics_recomputed": False,
        "Q4_topology_recomputed": False,
        "endpoint_graph_recomputed": False,
        "event_pairs_recomputed_from_existing_endpoints": True,
        "primary_gateway_window": "INTER_ENDPOINT_PATH_ONLY",
        "endpoint_padding_gateway_role": "DIAGNOSTIC_ONLY",
        "reconstruction_destination_core_complete": True,
        "events_gateway_label_changed_from_padded": core_audit[
            "events_gateway_label_changed_from_padded"
        ],
        "snapshot_review_selected_events": snapshot_result[
            "selected_events"
        ],
        "snapshot_source_gateway_destination_coverage": (
            f"{snapshot_result['events_with_complete_source_gateway_destination_coverage']}"
            f"/{snapshot_result['selected_events']}"
        ),
        "snapshot_destination_core_coverage": (
            f"{snapshot_result['events_with_complete_destination_core_in_all_snapshots']}"
            f"/{snapshot_result['selected_events']}"
        ),
        "frozen_reference_audit_required": True,
        "elapsed_seconds_path": time.time() - started,
    }
    (output / "PATH_FINAL_STATUS.txt").write_text(
        "\n".join(f"{key}={value}" for key, value in status.items())
        + "\n",
        encoding="utf-8",
    )
    write_json(
        output / "PATH_RUN_MANIFEST.json",
        {
            "status": status,
            "prerequisites": prerequisites,
            "old_event_totals": old_totals,
            "new_event_totals": new_totals,
            "event_result": result,
            "destination_core_audit": core_audit,
            "snapshot_result": snapshot_result,
            "config": config["gateway"],
        },
    )
    (output / "PATH_ACCEPTANCE_REPORT.md").write_text(
        f"""# FeC-Path path-reconstruction layer Acceptance Report

## Preserved event result

{comparison.to_markdown(index=False)}

TP→TP remains exactly zero. No threshold was loosened and no event was
manufactured.

## Gateway chronology correction

The primary gateway is now resolved only on frames strictly between the stable
source and destination endpoint runs. Endpoint-padding evidence is retained in
`padded_gateway_family_diagnostic` and cannot define the primary gateway.

Events whose primary label changed relative to the old padded diagnostic:
**{core_audit["events_gateway_label_changed_from_padded"]}**.

## Reconstruction endpoint cores

Reconstruction events with a complete destination six-Fe core:
**{core_audit["reconstruction_events_with_six_destination_core_Fe"]}/
{core_audit["reconstruction_event_count"]}**.

## Structural review set

Selected events: **{snapshot_result["selected_events"]}**.

Complete source → gateway → destination and source/destination-core coverage:
**{snapshot_result["coverage_pass"]}**.

Final scientific acceptance is determined by the integrated frozen-reference audit.
""",
        encoding="utf-8",
    )
    return {
        "status": status,
        "old_event_totals": old_totals,
        "new_event_totals": new_totals,
        "destination_core_audit": core_audit,
        "snapshot_result": snapshot_result,
    }
