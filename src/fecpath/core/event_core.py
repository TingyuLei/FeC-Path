from __future__ import annotations

import concurrent.futures as cf
import hashlib
import traceback
from collections import Counter
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd

from .geometry import active_shell_ids, core_ids_from_ranked, rank_gap_state
from .common import CASES, SURFACES, bootstrap_ci, parse_bool, safe_read_csv, t_interval

STATE_LABEL = {-1: "TP", 0: "UNRESOLVED", 1: "O"}
EVENT_CONTEXTS = (
    "O_TO_O_TRANSPORT",
    "TP_TO_TP_TRANSPORT",
    "O_TO_TP_RECONSTRUCTION",
    "TP_TO_O_RECONSTRUCTION",
)
GATEWAY_FAMILIES = ("CN5_FIRST", "CN6_FIRST", "CN7_FIRST")
EVIDENCE_NAMES = ("CN5", "CN6", "CN7")


def _event_id(*parts: Any) -> str:
    return "BASE" + hashlib.sha1("|".join(map(str, parts)).encode()).hexdigest()[:14].upper()


def _runs(series: np.ndarray) -> list[tuple[int, int, int]]:
    values = np.asarray(series, dtype=np.int8)
    result: list[tuple[int, int, int]] = []
    start = 0
    while start < len(values):
        state = int(values[start])
        stop = start + 1
        while stop < len(values) and int(values[stop]) == state:
            stop += 1
        if state != 0:
            result.append((state, start, stop - 1))
        start = stop
    return result


def _mode_tuple(values: list[tuple[int, ...]]) -> tuple[tuple[int, ...], float]:
    if not values:
        return tuple(), 0.0
    mode, count = Counter(values).most_common(1)[0]
    return mode, float(count / len(values))


def _core_and_shell_modes(
    ranked_ids: np.ndarray,
    shell_state: np.ndarray,
    omitted_rank: np.ndarray,
    start: int,
    end: int,
    carbon: int,
) -> tuple[tuple[int, ...], float, tuple[int, ...], float, int]:
    cores: list[tuple[int, ...]] = []
    shells: list[tuple[int, ...]] = []
    shell_sizes: list[int] = []
    for frame in range(max(0, start), min(ranked_ids.shape[0], end + 1)):
        cn = int(shell_state[frame, carbon])
        if cn not in (6, 7):
            continue
        ranked = ranked_ids[frame, carbon, :8]
        omitted = int(omitted_rank[frame, carbon])
        cores.append(core_ids_from_ranked(ranked, cn, omitted))
        shells.append(active_shell_ids(ranked, cn, omitted))
        shell_sizes.append(cn)
    core_mode, core_fraction = _mode_tuple(cores)
    shell_mode, shell_fraction = _mode_tuple(shells)
    shell_size = Counter(shell_sizes).most_common(1)[0][0] if shell_sizes else 0
    return core_mode, core_fraction, shell_mode, shell_fraction, int(shell_size)


def _max_run(mask: np.ndarray) -> tuple[int | None, int]:
    best_start: int | None = None
    best_length = 0
    start = 0
    values = np.asarray(mask, dtype=bool)
    while start < len(values):
        if not values[start]:
            start += 1
            continue
        stop = start + 1
        while stop < len(values) and values[stop]:
            stop += 1
        length = stop - start
        if length > best_length:
            best_start, best_length = start, length
        start = stop
    return best_start, best_length


def _first_run(mask: np.ndarray, minimum_frames: int = 1) -> tuple[int | None, int]:
    values = np.asarray(mask, dtype=bool)
    start = 0
    while start < len(values):
        if not values[start]:
            start += 1
            continue
        stop = start + 1
        while stop < len(values) and values[stop]:
            stop += 1
        length = stop - start
        if length >= minimum_frames:
            return start, length
        start = stop
    return None, 0


def _gateway_label(masks: tuple[np.ndarray, np.ndarray, np.ndarray], minimum_frames: int = 1) -> str:
    starts: list[tuple[int, str]] = []
    for mask, family in zip(masks, GATEWAY_FAMILIES):
        start, _ = _first_run(mask, minimum_frames)
        if start is not None:
            starts.append((int(start), family))
    if not starts:
        return "NO_CLEAR"
    earliest = min(item[0] for item in starts)
    first = [family for start, family in starts if start == earliest]
    return first[0] if len(first) == 1 else "SIMULTANEOUS_MIXED"


def _evidence_sequence(masks: tuple[np.ndarray, np.ndarray, np.ndarray]) -> str:
    starts = []
    for mask, name in zip(masks, EVIDENCE_NAMES):
        start, length = _first_run(mask, 1)
        if start is not None:
            starts.append((int(start), name, int(length)))
    starts.sort()
    return ">".join(f"{name}@{start}[{length}]" for start, name, length in starts) if starts else "NO_CLEAR"


def _mechanism(
    distances: np.ndarray,
    ranked_ids: np.ndarray,
    omitted_rank: np.ndarray,
    source_core: tuple[int, ...],
    source_shell: tuple[int, ...],
    source_shell_size: int,
    dt: float,
    config: dict,
) -> dict[str, Any]:
    if len(source_core) != 6:
        return {
            "gateway_family": "AMBIGUOUS_SOURCE_CORE",
            "gateway_dominance_robust": False,
            "gateway_labels_by_dominance": "",
            "gateway_min_frame_sensitivity": "",
            "gateway_sequence_primary": "NO_CLEAR",
            "path_resolved_fraction": 0.0,
            "cn5_max_residence_ps": 0.0,
            "cn6_max_residence_ps": 0.0,
            "cn7_max_residence_ps": 0.0,
            "gateway_persistence_frames": 0,
            "gateway_persistence_ps": 0.0,
            "gateway_persistence_grade": "NONE",
            "source_core_local_ids": "",
            "source_shell_local_ids": "",
            "source_shell_candidate_cn": 0,
            "cn7_core_motif_semantics": "gateway_evidence_only_not_identity_taxonomy",
        }
    if distances.size == 0 or len(distances) == 0:
        return {
            "gateway_family": "NO_PATH_FRAMES",
            "gateway_dominance_robust": False,
            "gateway_labels_by_dominance": "",
            "gateway_min_frame_sensitivity": "",
            "gateway_sequence_primary": "NO_CLEAR",
            "path_resolved_fraction": 0.0,
            "cn5_max_residence_ps": 0.0,
            "cn6_max_residence_ps": 0.0,
            "cn7_max_residence_ps": 0.0,
            "gateway_persistence_frames": 0,
            "gateway_persistence_ps": 0.0,
            "gateway_persistence_grade": "NONE",
            "source_core_local_ids": ";".join(map(str, source_core)),
            "source_shell_local_ids": ";".join(map(str, source_shell)),
            "source_shell_candidate_cn": source_shell_size,
            "cn7_core_motif_semantics": "gateway_evidence_only_not_identity_taxonomy",
        }
    source_core_set = set(source_core)
    source_shell_set = set(source_shell)
    labels: dict[str, str] = {}
    primary_masks: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None
    primary_resolved: np.ndarray | None = None

    for dominance in [float(v) for v in config["coordination"]["rank_gap_dominance_sensitivity"]]:
        shell, _, _ = rank_gap_state(
            distances,
            dominance_threshold=dominance,
            absolute_gap_threshold=float(config["coordination"]["minimum_winning_log_gap"]),
        )
        cn5 = np.zeros(len(shell), dtype=bool)
        cn6 = np.zeros(len(shell), dtype=bool)
        cn7 = np.zeros(len(shell), dtype=bool)
        for index, cn in enumerate(shell.astype(int)):
            ranked = ranked_ids[index, :8]
            omitted = int(omitted_rank[index])
            if cn == 5:
                active = set(active_shell_ids(ranked, 5, omitted))
                cn5[index] = len(active & source_core_set) == 5 and len(active - source_core_set) == 0
            elif cn == 6:
                active = set(active_shell_ids(ranked, 6, omitted))
                cn6[index] = len(active & source_core_set) == 5 and len(active - source_core_set) == 1
            elif cn == 7:
                active = set(active_shell_ids(ranked, 7, omitted))
                external = active - source_core_set
                new_external = external - source_shell_set
                entered = bool(new_external) or source_shell_size == 6
                cn7[index] = source_core_set.issubset(active) and len(external) == 1 and entered
        masks = (cn5, cn6, cn7)
        labels[f"d={dominance:.3f}"] = _gateway_label(masks, 1)
        if abs(dominance - float(config["coordination"]["primary_rank_gap_dominance"])) < 1e-12:
            primary_masks = tuple(mask.copy() for mask in masks)
            primary_resolved = shell != 0

    primary_key = f"d={float(config['coordination']['primary_rank_gap_dominance']):.3f}"
    primary = labels.get(primary_key, "NO_CLEAR")
    dominance_robust = (
        primary in GATEWAY_FAMILIES
        and len(set(labels.values())) == 1
    )

    if primary_masks is None:
        primary_masks = (np.zeros(0, bool), np.zeros(0, bool), np.zeros(0, bool))
    min_frame_labels = {
        f"frames={minimum}": _gateway_label(primary_masks, minimum)
        for minimum in [int(v) for v in config["coordination"]["gateway_minimum_frame_sensitivity"]]
    }
    max_runs = [_max_run(mask)[1] for mask in primary_masks]
    family_index = {family: index for index, family in enumerate(GATEWAY_FAMILIES)}.get(primary)
    persistence_frames = max_runs[family_index] if family_index is not None else 0
    grade = (
        "NONE" if persistence_frames <= 0
        else "ONE_FRAME_TRANSIENT" if persistence_frames == 1
        else "TWO_FRAME_TRANSIENT" if persistence_frames == 2
        else "THREE_PLUS_FRAME"
    )
    return {
        "gateway_family": primary,
        "gateway_dominance_robust": bool(dominance_robust),
        "gateway_labels_by_dominance": ";".join(f"{key}:{value}" for key, value in labels.items()),
        "gateway_min_frame_sensitivity": ";".join(f"{key}:{value}" for key, value in min_frame_labels.items()),
        "gateway_sequence_primary": _evidence_sequence(primary_masks),
        "path_resolved_fraction": float(np.mean(primary_resolved)) if primary_resolved is not None and len(primary_resolved) else 0.0,
        "cn5_max_residence_ps": float(max_runs[0] * dt),
        "cn6_max_residence_ps": float(max_runs[1] * dt),
        "cn7_max_residence_ps": float(max_runs[2] * dt),
        "gateway_persistence_frames": int(persistence_frames),
        "gateway_persistence_ps": float(persistence_frames * dt),
        "gateway_persistence_grade": grade,
        "source_core_local_ids": ";".join(map(str, source_core)),
        "source_shell_local_ids": ";".join(map(str, source_shell)),
        "source_shell_candidate_cn": source_shell_size,
        "cn7_core_motif_semantics": "gateway_evidence_only_not_identity_taxonomy",
    }


def _window_state(stable: np.ndarray, carbon: int, start: int, end: int) -> int:
    values = stable[max(0, start): min(stable.shape[0], end + 1), carbon]
    nonzero = values[values != 0]
    if not len(nonzero):
        return 0
    state, count = Counter(nonzero.astype(int).tolist()).most_common(1)[0]
    return int(state) if count / len(values) >= 0.6 else 0


def _median_depth(depth: np.ndarray, carbon: int, start: int, end: int) -> float:
    values = depth[max(0, start): min(depth.shape[0], end + 1), carbon]
    return float(np.nanmedian(values)) if np.any(np.isfinite(values)) else np.nan


def _depth_context(source_depth: float, destination_depth: float, threshold: float) -> tuple[str, bool]:
    source_sub = np.isfinite(source_depth) and source_depth >= threshold - 1e-12
    dest_sub = np.isfinite(destination_depth) and destination_depth >= threshold - 1e-12
    if source_sub and dest_sub:
        return "SUBSURFACE", True
    if (not source_sub) and dest_sub:
        return "ENTRY_TO_SUBSURFACE", False
    if source_sub and (not dest_sub):
        return "EXIT_FROM_SUBSURFACE", False
    return "SURFACE_OR_ABOVE", False


def _reconstruction_events(
    surface: str,
    replicate: str,
    stable: np.ndarray,
    depth: np.ndarray,
    time_ps: np.ndarray,
    ranked_ids: np.ndarray,
    distances: np.ndarray,
    shell_state: np.ndarray,
    omitted_rank: np.ndarray,
    config: dict,
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    dt = float(np.median(np.diff(time_ps))) if len(time_ps) > 1 else 0.01
    max_gap_frames = max(1, int(round(float(config["event_detection"]["maximum_transition_gap_ps"]) / max(dt, 1e-12))))
    threshold = float(config["kinetics"]["primary_threshold_layers"])
    for carbon in range(stable.shape[1]):
        stable_runs = _runs(stable[:, carbon])
        for position in range(len(stable_runs) - 1):
            source_state, source_start, source_end = stable_runs[position]
            destination_state, destination_start, destination_end = stable_runs[position + 1]
            if source_state == destination_state:
                continue
            gap_frames = destination_start - source_end - 1
            if gap_frames > max_gap_frames:
                continue
            source_core, core_fraction, source_shell, shell_fraction, source_shell_size = _core_and_shell_modes(
                ranked_ids, shell_state, omitted_rank, source_start, source_end, carbon
            )
            destination_core, destination_core_fraction, destination_shell, destination_shell_fraction, destination_shell_size = _core_and_shell_modes(
                ranked_ids, shell_state, omitted_rank,
                destination_start, destination_end, carbon,
            )

            # path-reconstruction layer: the primary gateway is resolved strictly inside the
            # inter-endpoint path. Endpoint padding is retained only as a
            # precursor/postcursor diagnostic and cannot define gateway_family.
            path_start = source_end + 1
            path_end = destination_start - 1
            mechanism = _mechanism(
                distances[path_start:path_end + 1, carbon, :8],
                ranked_ids[path_start:path_end + 1, carbon, :8],
                omitted_rank[path_start:path_end + 1, carbon],
                source_core, source_shell, source_shell_size, dt, config,
            )
            pad = max(0, int(config["coordination"]["gateway_window_padding_frames"]))
            padded_start = max(0, path_start - pad)
            padded_end = min(
                stable.shape[0] - 1,
                max(path_end, path_start) + pad,
            )
            padded_mechanism = _mechanism(
                distances[padded_start:padded_end + 1, carbon, :8],
                ranked_ids[padded_start:padded_end + 1, carbon, :8],
                omitted_rank[padded_start:padded_end + 1, carbon],
                source_core, source_shell, source_shell_size, dt, config,
            )
            mechanism.update({
                "gateway_window_semantics": "INTER_ENDPOINT_PATH_ONLY",
                "gateway_path_start_frame": int(path_start),
                "gateway_path_end_frame": int(path_end),
                "gateway_path_frame_count": int(max(0, path_end - path_start + 1)),
                "padded_gateway_family_diagnostic": padded_mechanism["gateway_family"],
                "padded_gateway_sequence_diagnostic": padded_mechanism["gateway_sequence_primary"],
                "gateway_label_changed_from_padded": bool(
                    mechanism["gateway_family"] != padded_mechanism["gateway_family"]
                ),
                "gateway_padding_frames_diagnostic": int(pad),
            })
            source_depth = _median_depth(depth, carbon, source_start, source_end)
            destination_depth = _median_depth(depth, carbon, destination_start, destination_end)
            depth_context, subsurface_event = _depth_context(source_depth, destination_depth, threshold)
            destination_residence = float((destination_end - destination_start + 1) * dt)
            source_label = STATE_LABEL[source_state]
            destination_label = STATE_LABEL[destination_state]
            rows.append({
                "event_id": _event_id(surface, replicate, carbon, source_end, destination_start, "R"),
                "surface": surface,
                "replicate": replicate,
                "carbon_local_index": carbon,
                "center_frame": int(round((source_end + destination_start) / 2)),
                "center_time_ps": float((time_ps[source_end] + time_ps[destination_start]) / 2),
                "source_start_frame": source_start,
                "source_end_frame": source_end,
                "destination_start_frame": destination_start,
                "destination_end_frame": destination_end,
                "source_endpoint_motif": source_label,
                "destination_endpoint_motif": destination_label,
                "event_context": f"{source_label}_TO_{destination_label}_RECONSTRUCTION",
                "event_kind": "COORDINATION_RECONSTRUCTION",
                "transition_gap_ps": float(max(0, gap_frames) * dt),
                "source_endpoint_residence_ps": float((source_end - source_start + 1) * dt),
                "destination_endpoint_residence_ps": destination_residence,
                "source_core_mode_fraction": core_fraction,
                "source_shell_mode_fraction": shell_fraction,
                "destination_core_mode_fraction": destination_core_fraction,
                "destination_shell_mode_fraction": destination_shell_fraction,
                "destination_core_local_ids": ";".join(map(str, destination_core)),
                "destination_shell_local_ids": ";".join(map(str, destination_shell)),
                "destination_shell_candidate_cn": destination_shell_size,
                "shared_endpoint_core_Fe_count": len(
                    set(source_core) & set(destination_core)
                ),
                "same_six_Fe_core": bool(
                    len(source_core) == 6
                    and source_core == destination_core
                ),
                "source_depth_layers_median": source_depth,
                "destination_depth_layers_median": destination_depth,
                "depth_context": depth_context,
                "subsurface_event": subsurface_event,
                "committed_0p10": destination_residence + 1e-12 >= 0.10,
                "committed_0p20": destination_residence + 1e-12 >= 0.20,
                **mechanism,
            })
    return rows


def _transport_events(
    old_events: pd.DataFrame,
    surface: str,
    replicate: str,
    stable: np.ndarray,
    depth: np.ndarray,
    time_ps: np.ndarray,
    ranked_ids: np.ndarray,
    distances: np.ndarray,
    shell_state: np.ndarray,
    omitted_rank: np.ndarray,
    config: dict,
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    if old_events.empty:
        return rows
    for column in ["geometric_site_changed", "local_lattice_fit_ok", "site_recrossing_0p10ps", "site_recrossing_0p20ps"]:
        old_events[column] = parse_bool(old_events[column]) if column in old_events else False
    numeric = [
        "carbon_local_index", "center_frame", "center_time_ps", "source_start_frame", "source_end_frame",
        "destination_start_frame", "destination_end_frame", "source_site_index", "destination_site_index",
        "net_displacement_A", "source_geometric_residence_ps", "destination_geometric_residence_ps",
    ]
    for column in numeric:
        old_events[column] = pd.to_numeric(old_events.get(column, np.nan), errors="coerce")
    eligible = old_events[
        old_events.geometric_site_changed
        & old_events.local_lattice_fit_ok
        & old_events.net_displacement_A.ge(float(config["event_detection"]["migration_min_displacement_A"]) - 1e-12)
    ].copy()
    dt = float(np.median(np.diff(time_ps))) if len(time_ps) > 1 else 0.01
    threshold = float(config["kinetics"]["primary_threshold_layers"])
    for row in eligible.itertuples(index=False):
        carbon = int(row.carbon_local_index)
        if carbon < 0 or carbon >= stable.shape[1]:
            continue
        source_start, source_end = int(row.source_start_frame), int(row.source_end_frame)
        destination_start, destination_end = int(row.destination_start_frame), int(row.destination_end_frame)
        source_state = _window_state(stable, carbon, source_start, source_end)
        destination_state = _window_state(stable, carbon, destination_start, destination_end)
        if source_state == 0 or source_state != destination_state:
            continue
        source_core, core_fraction, source_shell, shell_fraction, source_shell_size = _core_and_shell_modes(
            ranked_ids, shell_state, omitted_rank, source_start, source_end, carbon
        )
        pad = max(0, int(config["coordination"]["gateway_window_padding_frames"]))
        path_start = max(0, source_end + 1 - pad)
        path_end = min(stable.shape[0] - 1, max(destination_start - 1, source_end + 1) + pad)
        mechanism = _mechanism(
            distances[path_start:path_end + 1, carbon, :8],
            ranked_ids[path_start:path_end + 1, carbon, :8],
            omitted_rank[path_start:path_end + 1, carbon],
            source_core, source_shell, source_shell_size, dt, config,
        )
        source_depth = _median_depth(depth, carbon, source_start, source_end)
        destination_depth = _median_depth(depth, carbon, destination_start, destination_end)
        depth_context, subsurface_event = _depth_context(source_depth, destination_depth, threshold)
        label = STATE_LABEL[source_state]
        rows.append({
            "event_id": _event_id(surface, replicate, carbon, int(row.center_frame), "T", getattr(row, "event_id", "")),
            "source_event_id": getattr(row, "event_id", ""),
            "surface": surface,
            "replicate": replicate,
            "carbon_local_index": carbon,
            "center_frame": int(row.center_frame),
            "center_time_ps": float(row.center_time_ps),
            "source_start_frame": source_start,
            "source_end_frame": source_end,
            "destination_start_frame": destination_start,
            "destination_end_frame": destination_end,
            "source_endpoint_motif": label,
            "destination_endpoint_motif": label,
            "event_context": f"{label}_TO_{label}_TRANSPORT",
            "event_kind": "INTERSTITIAL_TRANSPORT",
            "source_site_index": int(row.source_site_index) if np.isfinite(row.source_site_index) else -1,
            "destination_site_index": int(row.destination_site_index) if np.isfinite(row.destination_site_index) else -1,
            "net_displacement_A": float(row.net_displacement_A),
            "source_endpoint_residence_ps": float(row.source_geometric_residence_ps),
            "destination_endpoint_residence_ps": float(row.destination_geometric_residence_ps),
            "source_core_mode_fraction": core_fraction,
            "source_shell_mode_fraction": shell_fraction,
            "source_depth_layers_median": source_depth,
            "destination_depth_layers_median": destination_depth,
            "depth_context": depth_context,
            "subsurface_event": subsurface_event,
            "committed_0p10": bool(not row.site_recrossing_0p10ps),
            "committed_0p20": bool(not row.site_recrossing_0p20ps),
            **mechanism,
        })
    return rows


def _pair_reverse_reconstruction(events: pd.DataFrame, window_ps: float) -> pd.DataFrame:
    events = events.copy()
    events["reversible_episode_id"] = ""
    events["reversible_episode_role"] = "SINGLE"
    events["unique_committed_event_0p20"] = events.committed_0p20.astype(bool)
    reconstruction = events[events.event_kind == "COORDINATION_RECONSTRUCTION"].sort_values(
        ["carbon_local_index", "center_time_ps"]
    )
    used: set[int] = set()
    for carbon, group in reconstruction.groupby("carbon_local_index", sort=False):
        indices = list(group.index)
        for position, index in enumerate(indices):
            if index in used:
                continue
            first = events.loc[index]
            reverse = {
                "O_TO_TP_RECONSTRUCTION": "TP_TO_O_RECONSTRUCTION",
                "TP_TO_O_RECONSTRUCTION": "O_TO_TP_RECONSTRUCTION",
            }.get(str(first.event_context))
            partner = None
            if reverse:
                for candidate in indices[position + 1:]:
                    if candidate in used:
                        continue
                    second = events.loc[candidate]
                    delta = float(second.center_time_ps - first.center_time_ps)
                    if delta > window_ps + 1e-12:
                        break
                    if str(second.event_context) == reverse:
                        partner = candidate
                        break
            if partner is not None:
                used.update([index, partner])
                episode = _event_id(first.surface, first.replicate, carbon, first.event_id, events.loc[partner].event_id, "EP")
                events.loc[index, ["reversible_episode_id", "reversible_episode_role"]] = [episode, "OUTBOUND"]
                events.loc[partner, ["reversible_episode_id", "reversible_episode_role"]] = [episode, "RETURN"]
                events.loc[partner, "unique_committed_event_0p20"] = False
    return events


def _worker(task: dict[str, Any]) -> dict[str, Any]:
    try:
        surface, replicate = task["surface"], task["replicate"]
        descriptor, sidecar = Path(task["descriptor"]), Path(task["sidecar"])
        old_event_file, output = Path(task["old_event_file"]), Path(task["output"])
        config = task["config"]
        output.parent.mkdir(parents=True, exist_ok=True)
        with h5py.File(descriptor, "r") as source, h5py.File(sidecar, "r") as core:
            time_ps = np.asarray(source["time_ps"][:], dtype=np.float64)
            depth = np.asarray(source["depth_layers"][:], dtype=np.float32)
            distances = np.asarray(source["neighbor_distances_A"][:, :, :8], dtype=np.float32)
            ranked_ids = np.asarray(source["neighbor_fe_local_ids"][:, :, :8], dtype=np.int32)
            stable = np.asarray(core["stable_endpoint_core_state"][:], dtype=np.int8)
            shell_state = np.asarray(core["shell_candidate_cn"][:], dtype=np.int8)
            omitted_rank = np.asarray(core["omitted_rank_from_first_seven"][:], dtype=np.uint8)
            q4_core = np.asarray(core["q4_endpoint_nearest_six_core"][:], dtype=np.float32)
        reconstruction = _reconstruction_events(
            surface, replicate, stable, depth, time_ps, ranked_ids, distances, shell_state, omitted_rank, config
        )
        transport = _transport_events(
            safe_read_csv(old_event_file), surface, replicate, stable, depth, time_ps,
            ranked_ids, distances, shell_state, omitted_rank, config
        )
        events = pd.DataFrame(reconstruction + transport)
        if events.empty:
            events = pd.DataFrame(columns=[
                "event_id", "surface", "replicate", "carbon_local_index", "center_frame", "center_time_ps",
                "source_start_frame", "source_end_frame", "destination_start_frame", "destination_end_frame",
                "source_endpoint_motif", "destination_endpoint_motif", "event_context", "event_kind",
                "committed_0p10", "committed_0p20", "unique_committed_event_0p20",
                "gateway_family", "gateway_dominance_robust", "path_resolved_fraction",
                "source_core_mode_fraction", "destination_endpoint_residence_ps", "subsurface_event",
            ])
        if len(events):
            events = _pair_reverse_reconstruction(events, float(config["event_detection"]["excursion_merge_window_ps"]))
            source_q4, destination_q4 = [], []
            for row in events.itertuples(index=False):
                carbon = int(row.carbon_local_index)
                source_q4.append(float(np.nanmedian(q4_core[int(row.source_start_frame):int(row.source_end_frame) + 1, carbon])))
                destination_q4.append(float(np.nanmedian(q4_core[int(row.destination_start_frame):int(row.destination_end_frame) + 1, carbon])))
            events["source_endpoint_q4_median"] = source_q4
            events["destination_endpoint_q4_median"] = destination_q4
            events = events.sort_values(["center_time_ps", "carbon_local_index", "event_kind"]).reset_index(drop=True)
        events.to_csv(output, index=False, compression="gzip")
        counts = Counter(events.event_context.astype(str)) if len(events) else Counter()
        return {
            "ok": True, "surface": surface, "replicate": replicate, "event_file": str(output.resolve()),
            "event_count": int(len(events)),
            "subsurface_event_count": int(events.subsurface_event.astype(bool).sum()) if len(events) else 0,
            "gateway_dominance_robust_count": int(events.gateway_dominance_robust.astype(bool).sum()) if len(events) else 0,
            **{f"count_{key.lower()}": int(value) for key, value in counts.items()},
        }
    except Exception as exc:
        return {
            "ok": False, "surface": task.get("surface"), "replicate": task.get("replicate"),
            "error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc(),
        }


def _summaries(events: pd.DataFrame, config: dict, output_dir: Path) -> dict[str, Any]:
    output_dir = Path(output_dir)
    replicate_rows: list[dict[str, Any]] = []
    for surface, replicate in CASES:
        group = events[(events.surface == surface) & (events.replicate == replicate)]
        main = group[
            group.subsurface_event.astype(bool)
            & group.committed_0p20.astype(bool)
            & group.unique_committed_event_0p20.astype(bool)
        ] if len(group) else group
        robust = main[
            main.gateway_dominance_robust.astype(bool)
            & main.gateway_family.isin(GATEWAY_FAMILIES)
        ] if len(main) else main
        row: dict[str, Any] = {
            "surface": surface,
            "replicate": replicate,
            "event_count_all_depths": int(len(group)),
            "subsurface_unique_committed_event_count": int(len(main)),
            "subsurface_dominance_robust_gateway_count": int(len(robust)),
        }
        for context in EVENT_CONTEXTS:
            context_all = group[group.event_context == context]
            context_main = main[main.event_context == context]
            context_robust = robust[robust.event_context == context]
            key = context.lower()
            row[f"{key}_count_all_depths"] = int(len(context_all))
            row[f"{key}_subsurface_unique_committed_count"] = int(len(context_main))
            row[f"{key}_subsurface_robust_gateway_count"] = int(len(context_robust))
        replicate_rows.append(row)
    replicate_table = pd.DataFrame(replicate_rows)
    replicate_table.to_csv(output_dir / "event_summary_by_replicate.csv", index=False)

    surface_rows = []
    metrics = [c for c in replicate_table.columns if c not in {"surface", "replicate"}]
    for surface in SURFACES:
        for metric in metrics:
            values = replicate_table.loc[replicate_table.surface == surface, metric].to_numpy(float)
            mean, low, high = t_interval(values)
            boot_low, boot_high = bootstrap_ci(
                values, samples=int(config["statistics"]["bootstrap_samples"]),
                seed=int(config["statistics"]["bootstrap_seed"]),
            )
            surface_rows.append({
                "surface": surface, "metric": metric, "replicate_mean": mean,
                "t_ci95_low": low, "t_ci95_high": high,
                "bootstrap_ci95_low": boot_low, "bootstrap_ci95_high": boot_high,
                "n_replicates": len(values),
            })
    pd.DataFrame(surface_rows).to_csv(output_dir / "event_summary_by_surface.csv", index=False)

    main = events[
        events.subsurface_event.astype(bool)
        & events.committed_0p20.astype(bool)
        & events.unique_committed_event_0p20.astype(bool)
        & events.gateway_dominance_robust.astype(bool)
        & events.gateway_family.isin(GATEWAY_FAMILIES)
    ].copy() if len(events) else events
    cross_rows = []
    for surface, replicate in CASES:
        group = main[(main.surface == surface) & (main.replicate == replicate)]
        for context in EVENT_CONTEXTS:
            context_group = group[group.event_context == context]
            total = len(context_group)
            for family in GATEWAY_FAMILIES:
                count = int((context_group.gateway_family == family).sum())
                cross_rows.append({
                    "surface": surface, "replicate": replicate, "event_context": context,
                    "gateway_family": family, "event_count": count,
                    "total_robust_gateways_in_context": total,
                    "fraction_among_context": float(count / total) if total else np.nan,
                })
    cross_rep = pd.DataFrame(cross_rows)
    cross_rep.to_csv(output_dir / "gateway_cross_table_by_replicate.csv", index=False)
    cross_surface_rows = []
    for (surface, context, family), group in cross_rep.groupby(["surface", "event_context", "gateway_family"], sort=False):
        values = group.fraction_among_context.to_numpy(float)
        values = values[np.isfinite(values)]
        mean, low, high = t_interval(values)
        cross_surface_rows.append({
            "surface": surface, "event_context": context, "gateway_family": family,
            "replicate_mean_fraction": mean,
            "replicate_ci95_low": max(0.0, low) if np.isfinite(low) else np.nan,
            "replicate_ci95_high": min(1.0, high) if np.isfinite(high) else np.nan,
            "total_events": int(group.event_count.sum()), "replicate_support": int(len(values)),
        })
    cross_surface = pd.DataFrame(cross_surface_rows)
    cross_surface.to_csv(output_dir / "gateway_cross_table_by_surface.csv", index=False)

    # Persistence distribution and sequence audit.
    if len(main):
        persistence = (
            main.groupby(["surface", "event_context", "gateway_family", "gateway_persistence_grade"], dropna=False)
            .size().reset_index(name="event_count")
        )
        sequence = (
            main.groupby(["event_context", "gateway_family", "gateway_sequence_primary"], dropna=False)
            .size().reset_index(name="event_count").sort_values("event_count", ascending=False)
        )
    else:
        persistence = pd.DataFrame(columns=["surface", "event_context", "gateway_family", "gateway_persistence_grade", "event_count"])
        sequence = pd.DataFrame(columns=["event_context", "gateway_family", "gateway_sequence_primary", "event_count"])
    persistence.to_csv(output_dir / "gateway_persistence_distribution.csv", index=False)
    sequence.to_csv(output_dir / "gateway_sequence_audit.csv", index=False)

    representative = main.copy()
    if len(representative):
        representative["representative_score"] = (
            100.0 + representative.path_resolved_fraction.fillna(0) * 20.0
            + representative.source_core_mode_fraction.fillna(0) * 10.0
            + representative.gateway_persistence_frames.fillna(0).clip(upper=10) * 2.0
            + representative.destination_endpoint_residence_ps.fillna(0).clip(upper=1.0) * 5.0
        )
        if "registration_qualified" in representative.columns:
            source_fit = pd.to_numeric(
                representative.get("source_endpoint_fit_ok_fraction"),
                errors="coerce",
            ).fillna(0.0)
            destination_fit = pd.to_numeric(
                representative.get("destination_endpoint_fit_ok_fraction"),
                errors="coerce",
            ).fillna(0.0)
            source_rms = pd.to_numeric(
                representative.get("source_endpoint_fit_rms_median_A"),
                errors="coerce",
            )
            destination_rms = pd.to_numeric(
                representative.get("destination_endpoint_fit_rms_median_A"),
                errors="coerce",
            )
            endpoint_fit = np.minimum(source_fit, destination_fit)
            endpoint_rms = np.maximum(source_rms, destination_rms)
            registration_bonus = (
                representative["registration_qualified"].fillna(False).astype(bool).astype(float) * 30.0
                + endpoint_fit.clip(lower=0.0, upper=1.0) * 20.0
                + (0.35 - endpoint_rms).clip(lower=0.0, upper=0.35) * 20.0
            )
            representative["representative_score"] += registration_bonus.fillna(0.0)
        selected_parts = []
        per_stratum = int(config["event_detection"]["representatives_per_surface_context_mechanism"])
        for _, group in representative.groupby(["surface", "event_context", "gateway_family"], sort=False):
            selected_parts.append(group.nlargest(per_stratum, "representative_score"))
        selected = pd.concat(selected_parts, ignore_index=True) if selected_parts else pd.DataFrame()
    else:
        selected = pd.DataFrame()
    selected.to_csv(output_dir / "representative_event_candidates.csv", index=False)
    return {
        "event_count": int(len(events)),
        "subsurface_unique_committed_event_count": int(
            (events.subsurface_event.astype(bool) & events.committed_0p20.astype(bool) & events.unique_committed_event_0p20.astype(bool)).sum()
        ) if len(events) else 0,
        "dominance_robust_gateway_count": int(len(main)),
        "representative_count": int(len(selected)),
    }
