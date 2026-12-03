from __future__ import annotations

import json
import math
import re
import shutil
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd

from ..raw.xyz import XYZFrame, iter_xyz
from .geometry import minimum_image
from .common import parse_bool, sanitize_filename


_GATEWAY_TOKEN = {
    "CN5_FIRST": "CN5",
    "CN6_FIRST": "CN6",
    "CN7_FIRST": "CN7",
}


def _as_int(value: Any, default: int = 0) -> int:
    try:
        if pd.isna(value):
            return int(default)
        return int(round(float(value)))
    except Exception:
        return int(default)


def _split_ids(value: Any) -> tuple[int, ...]:
    if value is None or pd.isna(value):
        return tuple()
    result = []
    for token in str(value).split(";"):
        token = token.strip()
        if not token:
            continue
        try:
            result.append(int(token))
        except ValueError:
            continue
    return tuple(result)


def _parse_gateway_run(
    sequence: Any,
    gateway_family: Any,
) -> tuple[int | None, int]:
    token = _GATEWAY_TOKEN.get(str(gateway_family), "")
    if not token:
        return None, 0
    pattern = re.compile(r"(CN5|CN6|CN7)@(\d+)\[(\d+)\]")
    for name, start, length in pattern.findall(str(sequence)):
        if name == token:
            return int(start), int(length)
    return None, 0


def resolve_event_role_frames(
    event: pd.Series | dict[str, Any],
    padding_frames: int,
) -> dict[str, int]:
    row = event if isinstance(event, dict) else event.to_dict()
    source_start = _as_int(row.get("source_start_frame"))
    source_end = _as_int(row.get("source_end_frame"), source_start)
    destination_start = _as_int(
        row.get("destination_start_frame"), source_end + 1
    )
    destination_end = _as_int(
        row.get("destination_end_frame"), destination_start
    )
    center = _as_int(
        row.get("center_frame"),
        round((source_end + destination_start) / 2),
    )

    source_mid = int(round((source_start + source_end) / 2))
    destination_mid = int(
        round((destination_start + destination_end) / 2)
    )
    path_lower = source_end + 1
    path_upper = destination_start - 1
    has_path = path_lower <= path_upper

    relative_start, length = _parse_gateway_run(
        row.get("gateway_sequence_primary", ""),
        row.get("gateway_family", ""),
    )
    semantics = str(
        row.get("gateway_window_semantics", "")
    )
    if semantics == "INTER_ENDPOINT_PATH_ONLY":
        gateway_window_start = source_end + 1
    else:
        gateway_window_start = max(
            0, source_end + 1 - int(padding_frames)
        )
    if relative_start is not None:
        gateway_first = gateway_window_start + relative_start
        gateway_mid = gateway_first + max(0, length - 1) // 2
    else:
        gateway_first = center
        gateway_mid = center

    if has_path:
        gateway_first = int(
            np.clip(gateway_first, path_lower, path_upper)
        )
        gateway_mid = int(
            np.clip(gateway_mid, path_lower, path_upper)
        )
        path_first = path_lower
    else:
        gateway_first = center
        gateway_mid = center
        path_first = center

    return {
        "source_endpoint_mid": max(0, source_mid),
        "source_endpoint_last": max(0, source_end),
        "path_first": max(0, path_first),
        "gateway_first": max(0, gateway_first),
        "gateway_mid": max(0, gateway_mid),
        "destination_endpoint_first": max(0, destination_start),
        "destination_endpoint_mid": max(0, destination_mid),
    }


def _json_safe(value: Any) -> Any:
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return None if not np.isfinite(value) else float(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(key): _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(item) for item in value]
    try:
        if pd.isna(value):
            return None
    except Exception:
        pass
    return value


def _write_local_xyz(
    path: Path,
    frame: XYZFrame,
    carbon_global_id: int,
    radius_A: float,
    forced_global_ids: set[int],
    event_id: str,
    roles: list[str],
    source_core_global_ids: tuple[int, ...],
    destination_core_global_ids: tuple[int, ...],
) -> dict[str, Any]:
    if frame.lattice is None:
        raise ValueError(f"Frame {frame.index} has no lattice")

    carbon_position = frame.positions[carbon_global_id]
    vectors = minimum_image(
        frame.positions - carbon_position,
        frame.lattice,
        (bool(frame.pbc[0]), bool(frame.pbc[1]), False),
    )
    distances = np.linalg.norm(vectors, axis=1)
    global_ids = np.arange(len(frame.symbols), dtype=np.int64)

    selected = (
        ((frame.symbols == "Fe") & (distances <= radius_A))
        | np.isin(global_ids, list(forced_global_ids))
    )
    selected[carbon_global_id] = False
    selected_ids = global_ids[selected]
    selected_vectors = vectors[selected]
    selected_distances = distances[selected]

    output_symbols = np.concatenate(
        [np.asarray(["C"]), frame.symbols[selected]]
    )
    output_positions = np.vstack(
        [carbon_position, carbon_position + selected_vectors]
    )
    output_ids = np.concatenate(
        [np.asarray([carbon_global_id], dtype=np.int64), selected_ids]
    )
    output_distances = np.concatenate(
        [np.asarray([0.0]), selected_distances]
    )
    source_set = set(source_core_global_ids)
    destination_set = set(destination_core_global_ids)
    core_role = []
    for atom_id in output_ids:
        if int(atom_id) == int(carbon_global_id):
            core_role.append("C")
        elif int(atom_id) in source_set and int(atom_id) in destination_set:
            core_role.append("BOTH_CORE")
        elif int(atom_id) in source_set:
            core_role.append("SOURCE_CORE")
        elif int(atom_id) in destination_set:
            core_role.append("DEST_CORE")
        else:
            core_role.append("NEIGHBOR")

    lattice_text = " ".join(
        f"{value:.10g}" for value in frame.lattice.reshape(-1)
    )
    role_text = ",".join(roles)
    with path.open("w", encoding="utf-8") as handle:
        handle.write(f"{len(output_symbols)}\n")
        handle.write(
            f'Lattice="{lattice_text}" pbc="T T F" '
            "Properties=species:S:1:pos:R:3:global_id:I:1:"
            "distance_to_C:R:1:review_role:S:1 "
            f'event_id="{event_id}" event_roles="{role_text}" '
            f"source_frame={frame.index} "
            f"target_carbon_global_id={carbon_global_id} "
            f"radius_A={radius_A}\n"
        )
        for symbol, position, atom_id, distance, atom_role in zip(
            output_symbols,
            output_positions,
            output_ids,
            output_distances,
            core_role,
        ):
            handle.write(
                f"{symbol} "
                f"{position[0]:.10f} {position[1]:.10f} "
                f"{position[2]:.10f} "
                f"{int(atom_id)} {float(distance):.10f} "
                f"{atom_role}\n"
            )

    return {
        "atom_count": int(len(output_symbols)),
        "Fe_count": int(np.count_nonzero(output_symbols == "Fe")),
        "source_core_atoms_present": int(
            len(source_set & set(map(int, output_ids)))
        ),
        "destination_core_atoms_present": int(
            len(destination_set & set(map(int, output_ids)))
        ),
    }


def _event_review_markdown(
    event: pd.Series,
    role_frames: dict[str, int],
) -> str:
    fields = {
        "Event ID": event.get("event_id"),
        "Surface": event.get("surface"),
        "Replicate": event.get("replicate"),
        "Carbon local index": event.get("carbon_local_index"),
        "Event context": event.get("event_context"),
        "Gateway family": event.get("gateway_family"),
        "Gateway sequence": event.get("gateway_sequence_primary"),
        "Source motif": event.get("source_endpoint_motif"),
        "Destination motif": event.get("destination_endpoint_motif"),
        "Source Q4 median": event.get("source_endpoint_q4_median"),
        "Destination Q4 median": event.get(
            "destination_endpoint_q4_median"
        ),
        "Registered displacement (A)": event.get(
            "registered_displacement_A"
        ),
        "Source core local IDs": event.get("source_core_local_ids"),
        "Destination core local IDs": event.get(
            "destination_core_local_ids"
        ),
        "Source fit-ok fraction": event.get(
            "source_endpoint_fit_ok_fraction"
        ),
        "Destination fit-ok fraction": event.get(
            "destination_endpoint_fit_ok_fraction"
        ),
        "Source fit RMS median (A)": event.get(
            "source_endpoint_fit_rms_median_A"
        ),
        "Destination fit RMS median (A)": event.get(
            "destination_endpoint_fit_rms_median_A"
        ),
    }
    lines = [
        f"# Event review: {event.get('event_id')}",
        "",
        "## Event metadata",
        "",
        "| Field | Value |",
        "|---|---|",
    ]
    for key, value in fields.items():
        lines.append(f"| {key} | {_json_safe(value)} |")

    lines += [
        "",
        "## Required structure frames",
        "",
        "| Role | Frame |",
        "|---|---:|",
    ]
    for role, frame in role_frames.items():
        lines.append(f"| {role} | {frame} |")

    lines += [
        "",
        "## Manual review",
        "",
        "- [ ] Source endpoint matches the recorded motif and six-Fe core.",
        "- [ ] Gateway frame matches the recorded CN5/CN6/CN7 chronology.",
        "- [ ] Destination endpoint matches the recorded motif and six-Fe core.",
        "- [ ] Carbon displacement/reconstruction is visually consistent with the event context.",
        "- [ ] Fe entering/leaving chronology is physically credible.",
        "- [ ] No periodic-boundary or whole-slab-drift artefact is visible.",
        "",
        "Reviewer notes:",
        "",
    ]
    return "\n".join(lines) + "\n"


def extract_path_snapshots(
    output_root: Path,
    config: dict,
) -> dict[str, Any]:
    output = Path(output_root)
    candidates_file = (
        output
        / "06_path_reconstruction"
        / "representative_event_candidates.csv"
    )
    if not candidates_file.is_file():
        raise FileNotFoundError(candidates_file)

    candidates = pd.read_csv(candidates_file, low_memory=False)
    if candidates.empty:
        return {
            "selected_events": 0,
            "snapshot_files": 0,
            "review_status": "NO_CANDIDATES",
        }

    selected = candidates[
        parse_bool(candidates.gateway_dominance_robust)
        & parse_bool(candidates.committed_0p20)
        & candidates.gateway_family.isin(
            ["CN5_FIRST", "CN6_FIRST", "CN7_FIRST"]
        )
    ].copy()
    if "unique_committed_event_0p20" in selected.columns:
        selected = selected[
            parse_bool(selected.unique_committed_event_0p20)
        ].copy()
    if selected.empty:
        return {
            "selected_events": 0,
            "snapshot_files": 0,
            "review_status": "NO_ROBUST_COMMITTED_CANDIDATES",
        }

    settings = config["path_snapshots"]
    maximum = int(settings["maximum_events"])
    selected = selected.sort_values(
        [
            "event_context",
            "gateway_family",
            "surface",
            "representative_score",
        ],
        ascending=[True, True, True, False],
    ).head(maximum)

    manifest = json.loads(
        (output / "RUN_MANIFEST.json").read_text(encoding="utf-8")
    )
    project_root = Path(manifest["inputs"]["project_root"])
    descriptor_dir = Path(manifest["inputs"]["descriptor_dir"])
    padding = int(settings["gateway_padding_frames"])
    radius = float(settings["local_radius_A"])

    snapshot_root = output / "10_representative_path_snapshots"
    if snapshot_root.exists():
        shutil.rmtree(snapshot_root)
    snapshot_root.mkdir(parents=True)

    descriptor_cache: dict[tuple[str, str], dict[str, np.ndarray]] = {}
    selected_rows = []
    for _, event in selected.iterrows():
        key = (str(event.surface), str(event.replicate))
        if key not in descriptor_cache:
            descriptor_path = (
                descriptor_dir
                / f"{event.surface}__{event.replicate}.h5"
            )
            with h5py.File(descriptor_path, "r") as source:
                descriptor_cache[key] = {
                    "carbon_global_ids": np.asarray(
                        source["carbon_global_ids"][:], dtype=np.int32
                    ),
                    "fe_global_ids": np.asarray(
                        source["fe_global_ids"][:], dtype=np.int32
                    ),
                }
        arrays = descriptor_cache[key]
        carbon_local = int(event.carbon_local_index)
        carbon_global = int(
            arrays["carbon_global_ids"][carbon_local]
        )
        source_core_local = _split_ids(
            event.get("source_core_local_ids")
        )
        destination_core_local = _split_ids(
            event.get("destination_core_local_ids")
        )
        source_core_global = tuple(
            int(arrays["fe_global_ids"][index])
            for index in source_core_local
            if 0 <= index < len(arrays["fe_global_ids"])
        )
        destination_core_global = tuple(
            int(arrays["fe_global_ids"][index])
            for index in destination_core_local
            if 0 <= index < len(arrays["fe_global_ids"])
        )
        role_frames = resolve_event_role_frames(event, padding)
        selected_rows.append({
            **event.to_dict(),
            "carbon_global_id": carbon_global,
            "source_core_global_ids": ";".join(
                map(str, source_core_global)
            ),
            "destination_core_global_ids": ";".join(
                map(str, destination_core_global)
            ),
            "trajectory": str(
                project_root
                / "repeat-fin"
                / str(event.surface).replace("Fe", "")
                / f"{event.replicate}.xyz"
            ),
            "role_frames": role_frames,
        })

    request_rows: list[dict[str, Any]] = []
    for event in selected_rows:
        frame_to_roles: dict[int, list[str]] = {}
        for role, frame_index in event["role_frames"].items():
            frame_to_roles.setdefault(int(frame_index), []).append(role)
        for frame_index, roles in frame_to_roles.items():
            request_rows.append({
                "trajectory": event["trajectory"],
                "frame": int(frame_index),
                "roles": roles,
                "event": event,
            })

    snapshot_rows: list[dict[str, Any]] = []
    grouped: dict[str, list[dict[str, Any]]] = {}
    for request in request_rows:
        grouped.setdefault(request["trajectory"], []).append(request)

    for trajectory, requests in grouped.items():
        by_frame: dict[int, list[dict[str, Any]]] = {}
        for request in requests:
            by_frame.setdefault(request["frame"], []).append(request)
        pending = set(by_frame)
        for frame in iter_xyz(Path(trajectory)):
            if frame.index not in pending:
                continue
            for request in by_frame[frame.index]:
                event = request["event"]
                event_id = str(event["event_id"])
                event_dir = snapshot_root / sanitize_filename(event_id)
                event_dir.mkdir(parents=True, exist_ok=True)
                roles = sorted(request["roles"])
                role_slug = "__".join(roles)
                target = (
                    event_dir
                    / f"{role_slug}__frame_{frame.index:06d}.xyz"
                )
                source_core_global = _split_ids(
                    event["source_core_global_ids"]
                )
                destination_core_global = _split_ids(
                    event["destination_core_global_ids"]
                )
                forced = (
                    set(source_core_global)
                    | set(destination_core_global)
                )
                write_result = _write_local_xyz(
                    target,
                    frame,
                    int(event["carbon_global_id"]),
                    radius,
                    forced,
                    event_id,
                    roles,
                    source_core_global,
                    destination_core_global,
                )
                snapshot_rows.append({
                    "event_id": event_id,
                    "surface": event["surface"],
                    "replicate": event["replicate"],
                    "event_context": event["event_context"],
                    "gateway_family": event["gateway_family"],
                    "frame": int(frame.index),
                    "roles": ";".join(roles),
                    "is_source_endpoint": any(
                        role.startswith("source_endpoint")
                        for role in roles
                    ),
                    "is_gateway_or_path": any(
                        role in {
                            "path_first",
                            "gateway_first",
                            "gateway_mid",
                        }
                        for role in roles
                    ),
                    "is_destination_endpoint": any(
                        role.startswith("destination_endpoint")
                        for role in roles
                    ),
                    "snapshot_file": str(target.relative_to(output)),
                    **write_result,
                })
            pending.remove(frame.index)
            if not pending:
                break
        if pending:
            raise RuntimeError(
                f"Trajectory ended before requested frames: "
                f"{trajectory}: {sorted(pending)[:10]}"
            )

    snapshot_table = pd.DataFrame(snapshot_rows)
    snapshot_table.to_csv(
        snapshot_root / "SNAPSHOT_MANIFEST.csv", index=False
    )

    review_rows = []
    for event in selected_rows:
        event_id = str(event["event_id"])
        event_dir = snapshot_root / sanitize_filename(event_id)
        event_dir.mkdir(parents=True, exist_ok=True)
        payload = {
            key: _json_safe(value)
            for key, value in event.items()
            if key != "role_frames"
        }
        payload["role_frames"] = _json_safe(event["role_frames"])
        (event_dir / "EVENT_REVIEW.json").write_text(
            json.dumps(payload, indent=2, ensure_ascii=False) + "\n",
            encoding="utf-8",
        )
        event_series = pd.Series(event)
        (event_dir / "EVENT_REVIEW.md").write_text(
            _event_review_markdown(
                event_series, event["role_frames"]
            ),
            encoding="utf-8",
        )

        event_snapshots = snapshot_table[
            snapshot_table.event_id == event_id
        ]
        source_present = bool(
            event_snapshots.is_source_endpoint.astype(bool).any()
        )
        gateway_present = bool(
            event_snapshots.is_gateway_or_path.astype(bool).any()
        )
        destination_present = bool(
            event_snapshots.is_destination_endpoint.astype(bool).any()
        )
        source_core_complete = bool(
            len(event_snapshots)
            and (event_snapshots.source_core_atoms_present >= 6).all()
        )
        destination_core_complete = bool(
            len(event_snapshots)
            and (event_snapshots.destination_core_atoms_present >= 6).all()
        )
        review_rows.append({
            "event_id": event_id,
            "surface": event["surface"],
            "replicate": event["replicate"],
            "event_context": event["event_context"],
            "gateway_family": event["gateway_family"],
            "gateway_window_semantics": event.get(
                "gateway_window_semantics", ""
            ),
            "padded_gateway_family_diagnostic": event.get(
                "padded_gateway_family_diagnostic", ""
            ),
            "gateway_label_changed_from_padded": event.get(
                "gateway_label_changed_from_padded", False
            ),
            "source_endpoint_snapshot_present": source_present,
            "gateway_snapshot_present": gateway_present,
            "destination_endpoint_snapshot_present": destination_present,
            "source_core_complete_in_all_snapshots": source_core_complete,
            "destination_core_complete_in_all_snapshots": destination_core_complete,
            "complete_source_gateway_destination_coverage": bool(
                source_present and gateway_present and destination_present
            ),
            "source_endpoint_correct": "",
            "gateway_correct": "",
            "destination_endpoint_correct": "",
            "event_context_correct": "",
            "Fe_identity_chronology_correct": "",
            "periodic_or_drift_artifact_absent": "",
            "manual_review_pass": "",
            "reviewer_notes": "",
        })

    review_table = pd.DataFrame(review_rows)
    review_table.to_csv(
        snapshot_root / "MANUAL_REVIEW_CHECKLIST.csv",
        index=False,
    )
    review_table[
        [
            "event_id",
            "surface",
            "replicate",
            "event_context",
            "gateway_family",
            "gateway_window_semantics",
            "padded_gateway_family_diagnostic",
            "gateway_label_changed_from_padded",
            "source_endpoint_snapshot_present",
            "gateway_snapshot_present",
            "destination_endpoint_snapshot_present",
            "source_core_complete_in_all_snapshots",
            "destination_core_complete_in_all_snapshots",
            "complete_source_gateway_destination_coverage",
        ]
    ].to_csv(
        snapshot_root / "SNAPSHOT_COVERAGE_AUDIT.csv",
        index=False,
    )

    context_counts = (
        review_table.groupby(
            ["event_context", "gateway_family"], dropna=False
        )
        .size()
        .rename("selected_events")
        .reset_index()
    )
    context_counts.to_csv(
        snapshot_root / "SELECTED_EVENT_COUNTS.csv",
        index=False,
    )

    complete_coverage = int(
        review_table[
            "complete_source_gateway_destination_coverage"
        ].astype(bool).sum()
    )
    tp_to_tp_count = int(
        (
            review_table.event_context
            == "TP_TO_TP_TRANSPORT"
        ).sum()
    )
    source_core_complete_count = int(
        review_table.source_core_complete_in_all_snapshots.astype(bool).sum()
    )
    destination_core_complete_count = int(
        review_table.destination_core_complete_in_all_snapshots.astype(bool).sum()
    )
    changed_from_padded_count = int(
        pd.Series(
            review_table.gateway_label_changed_from_padded
        ).fillna(False).astype(bool).sum()
    )
    summary = {
        "product": "FeC-Path path-reconstruction layer path-only gateway / destination-core review",
        "selected_events": int(len(review_table)),
        "snapshot_files": int(len(snapshot_table)),
        "events_with_complete_source_gateway_destination_coverage": (
            complete_coverage
        ),
        "events_with_complete_source_core_in_all_snapshots": (
            source_core_complete_count
        ),
        "events_with_complete_destination_core_in_all_snapshots": (
            destination_core_complete_count
        ),
        "events_with_gateway_label_changed_from_padded_diagnostic": (
            changed_from_padded_count
        ),
        "coverage_pass": bool(
            complete_coverage == len(review_table)
            and source_core_complete_count == len(review_table)
            and destination_core_complete_count == len(review_table)
        ),
        "TP_TO_TP_selected_events": tp_to_tp_count,
        "TP_TO_TP_policy": settings["tp_to_tp_policy"],
        "manual_snapshot_review_optional": True,
        "snapshot_root": str(snapshot_root.resolve()),
    }
    (snapshot_root / "REVIEW_SUMMARY.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    (snapshot_root / "REVIEW_SUMMARY.md").write_text(
        "# path-reconstruction layer path-only gateway / destination-core review\n\n"
        f"- Selected events: {summary['selected_events']}\n"
        f"- Snapshot XYZ files: {summary['snapshot_files']}\n"
        "- Complete source → gateway → destination coverage: "
        f"{complete_coverage}/{len(review_table)}\n"
        "- Complete source-core inclusion in all snapshots: "
        f"{source_core_complete_count}/{len(review_table)}\n"
        "- Complete destination-core inclusion in all snapshots: "
        f"{destination_core_complete_count}/{len(review_table)}\n"
        "- Gateway labels changed relative to the old padded diagnostic: "
        f"{changed_from_padded_count}\n"
        f"- TP→TP selected events: {tp_to_tp_count}\n"
        "- TP→TP result is preserved from calibrated baseline; this review "
        "does not attempt to recover or manufacture TP→TP events.\n"
        "- Complete the MANUAL_REVIEW_CHECKLIST.csv before "
        "scientific freeze.\n",
        encoding="utf-8",
    )
    return summary
