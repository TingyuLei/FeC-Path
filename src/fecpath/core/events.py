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

from .event_core import (
    EVENT_CONTEXTS,
    GATEWAY_FAMILIES,
    STATE_LABEL,
    _core_and_shell_modes,
    _depth_context,
    _mechanism,
    _median_depth,
    _pair_reverse_reconstruction,
    _reconstruction_events,
    _runs,
    _summaries,
)
from .common import CASES, safe_read_csv


def _event_id(*parts: Any) -> str:
    return "EVT" + hashlib.sha1("|".join(map(str, parts)).encode()).hexdigest()[:14].upper()


def _load_assignment(path: Path, n_frames: int, n_carbons: int) -> dict[str, np.ndarray]:
    """Load compact registered-coordinate layer registered-coordinate H5 or legacy CSV.

    registered-coordinate layer never requires a legacy site catalog. ``site_index`` is returned as
    -1 when the compact H5 is used.
    """
    path = Path(path)
    if path.suffix.lower() in {".h5", ".hdf5"}:
        with h5py.File(path, "r") as source:
            if not bool(source.attrs.get("complete", False)):
                raise ValueError(f"Incomplete registered-coordinate sidecar: {path}")
            registered = np.asarray(source["registered_xyz_A"][:], dtype=float)
            unwrapped = np.asarray(source["unwrapped_xyz_A"][:], dtype=float)
            fit_ok = np.asarray(source["local_lattice_fit_ok"][:], dtype=bool)
            fit_rms = np.asarray(source["local_lattice_fit_rms_A"][:], dtype=float)
        if registered.shape != (n_frames, n_carbons, 3):
            raise ValueError(
                f"registered shape {registered.shape} != "
                f"{(n_frames, n_carbons, 3)}"
            )
        if unwrapped.shape != registered.shape:
            raise ValueError("unwrapped/registered shape mismatch")
        if fit_ok.shape != (n_frames, n_carbons):
            raise ValueError("local_lattice_fit_ok shape mismatch")
        if fit_rms.shape != (n_frames, n_carbons):
            raise ValueError("local_lattice_fit_rms_A shape mismatch")
        return {
            "registered_xyz": registered,
            "unwrapped_xyz": unwrapped,
            "local_lattice_fit_ok": fit_ok,
            "local_lattice_fit_rms_A": fit_rms,
            "site_index": np.full((n_frames, n_carbons), -1.0, dtype=float),
        }

    columns = [
        "frame", "carbon_local_index",
        "registered_x_A", "registered_y_A", "registered_z_A",
        "c_unwrapped_x_A", "c_unwrapped_y_A", "c_unwrapped_z_A",
        "local_lattice_fit_ok", "local_lattice_fit_rms_A",
        "site_index",
    ]
    table = pd.read_csv(path, usecols=columns, low_memory=False)
    expected = n_frames * n_carbons
    if len(table) != expected:
        raise ValueError(f"assignment rows {len(table)} != {expected}")
    frame = pd.to_numeric(table.frame, errors="coerce").to_numpy(np.int64)
    carbon = pd.to_numeric(table.carbon_local_index, errors="coerce").to_numpy(np.int64)
    expected_frame = np.repeat(np.arange(n_frames, dtype=np.int64), n_carbons)
    expected_carbon = np.tile(np.arange(n_carbons, dtype=np.int64), n_frames)
    if not np.array_equal(frame, expected_frame) or not np.array_equal(carbon, expected_carbon):
        table = table.sort_values(["frame", "carbon_local_index"]).reset_index(drop=True)
    result: dict[str, np.ndarray] = {}
    for key in [
        "registered_x_A", "registered_y_A", "registered_z_A",
        "c_unwrapped_x_A", "c_unwrapped_y_A", "c_unwrapped_z_A",
        "local_lattice_fit_rms_A", "site_index",
    ]:
        result[key] = pd.to_numeric(table[key], errors="coerce").to_numpy(float).reshape(n_frames, n_carbons)
    fit = table["local_lattice_fit_ok"]
    if fit.dtype == bool:
        fit_values = fit.to_numpy(bool)
    else:
        fit_values = fit.astype(str).str.lower().isin(["true", "1", "yes"]).to_numpy(bool)
    result["local_lattice_fit_ok"] = fit_values.reshape(n_frames, n_carbons)
    result["registered_xyz"] = np.stack(
        [result["registered_x_A"], result["registered_y_A"], result["registered_z_A"]],
        axis=-1,
    )
    result["unwrapped_xyz"] = np.stack(
        [result["c_unwrapped_x_A"], result["c_unwrapped_y_A"], result["c_unwrapped_z_A"]],
        axis=-1,
    )
    return result


def _finite_median_xyz(
    values: np.ndarray,
    valid_mask: np.ndarray | None = None,
) -> np.ndarray:
    arr = np.asarray(values, dtype=float)
    valid = np.all(np.isfinite(arr), axis=1)
    if valid_mask is not None:
        valid &= np.asarray(valid_mask, dtype=bool).reshape(-1)
    return np.median(arr[valid], axis=0) if np.any(valid) else np.full(3, np.nan)


def _mode_site(values: np.ndarray) -> int:
    arr = pd.to_numeric(pd.Series(values.reshape(-1)), errors="coerce").dropna().astype(int)
    arr = arr[arr >= 0]
    return int(arr.mode().iloc[0]) if len(arr) else -1


def _direct_transport_events(
    surface: str,
    replicate: str,
    stable: np.ndarray,
    depth: np.ndarray,
    time_ps: np.ndarray,
    ranked_ids: np.ndarray,
    distances: np.ndarray,
    shell_state: np.ndarray,
    omitted_rank: np.ndarray,
    q4_core: np.ndarray,
    assignment: dict[str, np.ndarray],
    config: dict,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    rows: list[dict[str, Any]] = []
    funnel: list[dict[str, Any]] = []
    dt = float(np.median(np.diff(time_ps))) if len(time_ps) > 1 else 0.01
    settings = config["transport"]
    quality = config["transport_quality"]
    max_gap_frames = max(
        1, int(round(float(settings["maximum_endpoint_gap_ps"]) / max(dt, 1e-12)))
    )
    displacement_threshold = float(settings["registered_displacement_primary_A"])
    depth_threshold = float(config["kinetics"]["primary_threshold_layers"])
    fit_fraction_threshold = float(quality["primary_endpoint_fit_ok_fraction"])
    fit_rms_threshold = float(quality["primary_endpoint_fit_rms_max_A"])
    minimum_valid_frames = int(quality["minimum_valid_endpoint_frames"])

    for carbon in range(stable.shape[1]):
        runs = _runs(stable[:, carbon])
        for position in range(len(runs) - 1):
            source_state, source_start, source_end = runs[position]
            destination_state, destination_start, destination_end = runs[position + 1]
            if source_state != destination_state:
                continue

            context = (
                f"{STATE_LABEL[source_state]}_TO_"
                f"{STATE_LABEL[destination_state]}_TRANSPORT"
            )
            gap_frames = destination_start - source_end - 1

            source_fit = np.asarray(
                assignment["local_lattice_fit_ok"][
                    source_start:source_end + 1, carbon
                ],
                dtype=bool,
            )
            destination_fit = np.asarray(
                assignment["local_lattice_fit_ok"][
                    destination_start:destination_end + 1, carbon
                ],
                dtype=bool,
            )
            source_fit_rms = np.asarray(
                assignment["local_lattice_fit_rms_A"][
                    source_start:source_end + 1, carbon
                ],
                dtype=float,
            )
            destination_fit_rms = np.asarray(
                assignment["local_lattice_fit_rms_A"][
                    destination_start:destination_end + 1, carbon
                ],
                dtype=float,
            )

            source_valid_count = int(np.count_nonzero(source_fit))
            destination_valid_count = int(np.count_nonzero(destination_fit))
            source_fit_fraction = (
                float(np.mean(source_fit)) if len(source_fit) else 0.0
            )
            destination_fit_fraction = (
                float(np.mean(destination_fit)) if len(destination_fit) else 0.0
            )
            source_fit_rms_median = (
                float(np.nanmedian(source_fit_rms[source_fit]))
                if source_valid_count else np.nan
            )
            destination_fit_rms_median = (
                float(np.nanmedian(destination_fit_rms[destination_fit]))
                if destination_valid_count else np.nan
            )

            source_registration_qualified = bool(
                source_valid_count >= minimum_valid_frames
                and source_fit_fraction + 1e-12 >= fit_fraction_threshold
                and np.isfinite(source_fit_rms_median)
                and source_fit_rms_median <= fit_rms_threshold + 1e-12
            )
            destination_registration_qualified = bool(
                destination_valid_count >= minimum_valid_frames
                and destination_fit_fraction + 1e-12 >= fit_fraction_threshold
                and np.isfinite(destination_fit_rms_median)
                and destination_fit_rms_median <= fit_rms_threshold + 1e-12
            )
            registration_qualified = bool(
                source_registration_qualified
                and destination_registration_qualified
            )

            # Endpoint positions are estimated only from locally registered frames
            # that passed the fit-quality check. Path-frame fit is reported but
            # does not define the endpoint displacement.
            source_reg = _finite_median_xyz(
                assignment["registered_xyz"][
                    source_start:source_end + 1, carbon
                ],
                source_fit,
            )
            destination_reg = _finite_median_xyz(
                assignment["registered_xyz"][
                    destination_start:destination_end + 1, carbon
                ],
                destination_fit,
            )
            source_unwrapped = _finite_median_xyz(
                assignment["unwrapped_xyz"][
                    source_start:source_end + 1, carbon
                ],
                source_fit,
            )
            destination_unwrapped = _finite_median_xyz(
                assignment["unwrapped_xyz"][
                    destination_start:destination_end + 1, carbon
                ],
                destination_fit,
            )
            registered_displacement = float(
                np.linalg.norm(destination_reg - source_reg)
            )
            unwrapped_displacement = float(
                np.linalg.norm(destination_unwrapped - source_unwrapped)
            )

            source_depth = _median_depth(
                depth, carbon, source_start, source_end
            )
            destination_depth = _median_depth(
                depth, carbon, destination_start, destination_end
            )
            depth_context, subsurface_event = _depth_context(
                source_depth, destination_depth, depth_threshold
            )
            raw_displacement_qualified = bool(
                np.isfinite(registered_displacement)
                and registered_displacement + 1e-12 >= displacement_threshold
            )
            displacement_qualified = bool(
                registration_qualified and raw_displacement_qualified
            )

            funnel.append({
                "surface": surface,
                "replicate": replicate,
                "carbon_local_index": carbon,
                "event_context": context,
                "endpoint_pair": True,
                "gap_qualified": bool(gap_frames <= max_gap_frames),
                "source_registration_qualified": source_registration_qualified,
                "destination_registration_qualified": destination_registration_qualified,
                "registration_qualified": registration_qualified,
                "raw_displacement_qualified": raw_displacement_qualified,
                "displacement_qualified": displacement_qualified,
                "subsurface_event": bool(subsurface_event),
                "source_endpoint_fit_ok_fraction": source_fit_fraction,
                "destination_endpoint_fit_ok_fraction": destination_fit_fraction,
                "source_endpoint_fit_rms_median_A": source_fit_rms_median,
                "destination_endpoint_fit_rms_median_A": destination_fit_rms_median,
                "source_valid_registered_frames": source_valid_count,
                "destination_valid_registered_frames": destination_valid_count,
                "registered_displacement_A": registered_displacement,
                "gap_ps": float(max(0, gap_frames) * dt),
            })
            if gap_frames > max_gap_frames:
                continue
            if not registration_qualified:
                continue
            if not raw_displacement_qualified:
                continue

            source_core, core_fraction, source_shell, shell_fraction, source_shell_size = (
                _core_and_shell_modes(
                    ranked_ids, shell_state, omitted_rank,
                    source_start, source_end, carbon,
                )
            )
            destination_core, destination_core_fraction, _, _, _ = _core_and_shell_modes(
                ranked_ids, shell_state, omitted_rank,
                destination_start, destination_end, carbon,
            )
            shared_core = len(set(source_core) & set(destination_core))
            # path-reconstruction layer: primary gateway chronology is restricted to the
            # actual interval between the stable source and destination runs.
            # The padded window is diagnostic only.
            path_start = source_end + 1
            path_end = destination_start - 1
            mechanism = _mechanism(
                distances[path_start:path_end + 1, carbon, :8],
                ranked_ids[path_start:path_end + 1, carbon, :8],
                omitted_rank[path_start:path_end + 1, carbon],
                source_core, source_shell, source_shell_size, dt, config,
            )
            pad = max(
                0, int(config["coordination"]["gateway_window_padding_frames"])
            )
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
            source_site = _mode_site(
                assignment["site_index"][
                    source_start:source_end + 1, carbon
                ]
            )
            destination_site = _mode_site(
                assignment["site_index"][
                    destination_start:destination_end + 1, carbon
                ]
            )
            path_fit = np.asarray(
                assignment["local_lattice_fit_ok"][
                    source_end + 1:destination_start, carbon
                ],
                dtype=bool,
            )
            path_fit_rms = np.asarray(
                assignment["local_lattice_fit_rms_A"][
                    source_end + 1:destination_start, carbon
                ],
                dtype=float,
            )
            path_fit_ok_fraction = (
                float(np.mean(path_fit)) if len(path_fit) else np.nan
            )
            path_fit_rms_median = (
                float(np.nanmedian(path_fit_rms[path_fit]))
                if np.any(path_fit) else np.nan
            )
            destination_residence = float(
                (destination_end - destination_start + 1) * dt
            )
            source_residence = float(
                (source_end - source_start + 1) * dt
            )
            committed_0p10 = destination_residence + 1e-12 >= 0.10
            committed_0p20 = destination_residence + 1e-12 >= 0.20

            rows.append({
                "event_id": _event_id(
                    surface, replicate, carbon,
                    source_end, destination_start, "DIRECT_REG_QUALIFIED"
                ),
                "source_event_id": "",
                "surface": surface,
                "replicate": replicate,
                "carbon_local_index": carbon,
                "center_frame": int(
                    round((source_end + destination_start) / 2)
                ),
                "center_time_ps": float(
                    (time_ps[source_end] + time_ps[destination_start]) / 2
                ),
                "source_start_frame": source_start,
                "source_end_frame": source_end,
                "destination_start_frame": destination_start,
                "destination_end_frame": destination_end,
                "source_endpoint_motif": STATE_LABEL[source_state],
                "destination_endpoint_motif": STATE_LABEL[destination_state],
                "event_context": context,
                "event_kind": "INTERSTITIAL_TRANSPORT",
                "detection_channel": (
                    "DIRECT_STANDARD_CALIBRATED_"
                    "REGISTRATION_QUALIFIED_ENDPOINT_GRAPH"
                ),
                "legacy_candidate_event_dependency": False,
                "source_site_index": source_site,
                "destination_site_index": destination_site,
                "legacy_site_index_changed": bool(
                    source_site >= 0 and destination_site >= 0
                    and source_site != destination_site
                ),
                "registration_qualified": True,
                "registration_quality_policy": (
                    "both_endpoint_fit_fraction_and_rms_pass;"
                    "fit_ok_frames_only_for_endpoint_median"
                ),
                "source_endpoint_fit_ok_fraction": source_fit_fraction,
                "destination_endpoint_fit_ok_fraction": destination_fit_fraction,
                "source_endpoint_fit_rms_median_A": source_fit_rms_median,
                "destination_endpoint_fit_rms_median_A": destination_fit_rms_median,
                "source_valid_registered_frames": source_valid_count,
                "destination_valid_registered_frames": destination_valid_count,
                "path_fit_ok_fraction": path_fit_ok_fraction,
                "path_fit_rms_median_A": path_fit_rms_median,
                # Backward-compatible conservative endpoint-quality aliases.
                "local_fit_ok_fraction": min(
                    source_fit_fraction, destination_fit_fraction
                ),
                "local_fit_rms_median_A": max(
                    source_fit_rms_median, destination_fit_rms_median
                ),
                "registered_displacement_A": registered_displacement,
                "unwrapped_displacement_A": unwrapped_displacement,
                "net_displacement_A": registered_displacement,
                "transition_gap_ps": float(max(0, gap_frames) * dt),
                "source_endpoint_residence_ps": source_residence,
                "destination_endpoint_residence_ps": destination_residence,
                "source_core_mode_fraction": core_fraction,
                "destination_core_mode_fraction": destination_core_fraction,
                "source_shell_mode_fraction": shell_fraction,
                "source_core_local_ids": ";".join(map(str, source_core)),
                "destination_core_local_ids": ";".join(map(str, destination_core)),
                "shared_endpoint_core_Fe_count": shared_core,
                "same_six_Fe_core": bool(
                    len(source_core) == 6
                    and source_core == destination_core
                ),
                "source_depth_layers_median": source_depth,
                "destination_depth_layers_median": destination_depth,
                "depth_context": depth_context,
                "subsurface_event": subsurface_event,
                "committed_0p10": committed_0p10,
                "committed_0p20": committed_0p20,
                "source_endpoint_q4_median": float(
                    np.nanmedian(
                        q4_core[
                            source_start:source_end + 1, carbon
                        ]
                    )
                ),
                "destination_endpoint_q4_median": float(
                    np.nanmedian(
                        q4_core[
                            destination_start:destination_end + 1, carbon
                        ]
                    )
                ),
                **mechanism,
            })
    return rows, funnel


def _pair_reverse_transport(events: pd.DataFrame, window_ps: float, tolerance_A: float) -> pd.DataFrame:
    events = events.copy()
    if "reversible_episode_id" not in events:
        events["reversible_episode_id"] = ""
    if "reversible_episode_role" not in events:
        events["reversible_episode_role"] = "SINGLE"
    if "unique_committed_event_0p20" not in events:
        events["unique_committed_event_0p20"] = events.committed_0p20.astype(bool)
    transport = events[events.event_kind == "INTERSTITIAL_TRANSPORT"].sort_values(
        ["carbon_local_index", "center_time_ps"]
    )
    used: set[int] = set()
    for carbon, group in transport.groupby("carbon_local_index", sort=False):
        indices = list(group.index)
        for pos, index in enumerate(indices):
            if index in used:
                continue
            first = events.loc[index]
            partner = None
            for candidate in indices[pos + 1:]:
                if candidate in used:
                    continue
                second = events.loc[candidate]
                delta = float(second.center_time_ps - first.center_time_ps)
                if delta > window_ps + 1e-12:
                    break
                if str(second.event_context) != str(first.event_context):
                    continue
                # A->B followed by B->A is approximated by reversed legacy site IDs
                # when available, or by endpoint-core reversal.
                site_reverse = (
                    int(first.source_site_index) >= 0
                    and int(first.destination_site_index) >= 0
                    and int(second.source_site_index) == int(first.destination_site_index)
                    and int(second.destination_site_index) == int(first.source_site_index)
                )
                core_reverse = (
                    str(second.source_core_local_ids) == str(first.destination_core_local_ids)
                    and str(second.destination_core_local_ids) == str(first.source_core_local_ids)
                )
                if site_reverse or core_reverse:
                    partner = candidate
                    break
            if partner is not None:
                used.update([index, partner])
                episode = _event_id(
                    first.surface, first.replicate, carbon,
                    first.event_id, events.loc[partner].event_id, "TR_EP",
                )
                events.loc[index, ["reversible_episode_id", "reversible_episode_role"]] = [
                    episode, "OUTBOUND"
                ]
                events.loc[partner, ["reversible_episode_id", "reversible_episode_role"]] = [
                    episode, "RETURN"
                ]
                events.loc[partner, "unique_committed_event_0p20"] = False
    return events


def _worker(task: dict[str, Any]) -> dict[str, Any]:
    try:
        surface, replicate = task["surface"], task["replicate"]
        descriptor = Path(task["descriptor"])
        sidecar = Path(task["sidecar"])
        endpoint_cache = Path(task["endpoint_cache"])
        assignment_file = Path(task["assignment_file"])
        output = Path(task["output"])
        funnel_output = Path(task["funnel_output"])
        config = task["config"]
        output.parent.mkdir(parents=True, exist_ok=True)

        with (
            h5py.File(descriptor, "r") as source,
            h5py.File(sidecar, "r") as core,
            h5py.File(endpoint_cache, "r") as endpoint,
        ):
            time_ps = np.asarray(source["time_ps"][:], dtype=np.float64)
            depth = np.asarray(source["depth_layers"][:], dtype=np.float32)
            distances = np.asarray(
                source["neighbor_distances_A"][:, :, :8], dtype=np.float32
            )
            ranked_ids = np.asarray(
                source["neighbor_fe_local_ids"][:, :, :8], dtype=np.int32
            )
            stable = np.asarray(
                endpoint["stable_endpoint_state"][:], dtype=np.int8
            )
            shell_state = np.asarray(core["shell_candidate_cn"][:], dtype=np.int8)
            omitted_rank = np.asarray(
                core["omitted_rank_from_first_seven"][:], dtype=np.uint8
            )
            q4_core = np.asarray(
                core["q4_selected_six_core"][:], dtype=np.float32
            )

        assignment = _load_assignment(
            assignment_file, stable.shape[0], stable.shape[1]
        )
        reconstruction = _reconstruction_events(
            surface, replicate, stable, depth, time_ps, ranked_ids, distances,
            shell_state, omitted_rank, config,
        )
        transport, funnel = _direct_transport_events(
            surface, replicate, stable, depth, time_ps, ranked_ids, distances,
            shell_state, omitted_rank, q4_core, assignment, config,
        )
        events = pd.DataFrame(reconstruction + transport)
        if events.empty:
            events = pd.DataFrame(columns=[
                "event_id", "surface", "replicate", "carbon_local_index",
                "center_frame", "center_time_ps", "source_start_frame",
                "source_end_frame", "destination_start_frame",
                "destination_end_frame", "source_endpoint_motif",
                "destination_endpoint_motif", "event_context", "event_kind",
                "committed_0p10", "committed_0p20",
                "unique_committed_event_0p20", "gateway_family",
                "gateway_dominance_robust", "path_resolved_fraction",
                "source_core_mode_fraction", "destination_endpoint_residence_ps",
                "subsurface_event",
            ])
        if len(events):
            events = _pair_reverse_reconstruction(
                events, float(config["event_detection"]["excursion_merge_window_ps"])
            )
            events = _pair_reverse_transport(
                events,
                float(config["event_detection"]["excursion_merge_window_ps"]),
                float(config["transport"]["spatial_recross_tolerance_A"]),
            )
            # Reconstruction rows do not yet have the earlier detector detector fields.
            if "detection_channel" not in events:
                events["detection_channel"] = ""
            events.loc[
                events.event_kind == "COORDINATION_RECONSTRUCTION",
                "detection_channel",
            ] = "DIRECT_CALIBRATED_ENDPOINT_RUN_GRAPH"
            events["legacy_candidate_event_dependency"] = False
            if "source_endpoint_q4_median" not in events:
                events["source_endpoint_q4_median"] = np.nan
                events["destination_endpoint_q4_median"] = np.nan
            for index, row in events[
                events.event_kind == "COORDINATION_RECONSTRUCTION"
            ].iterrows():
                carbon = int(row.carbon_local_index)
                events.at[index, "source_endpoint_q4_median"] = float(
                    np.nanmedian(
                        q4_core[
                            int(row.source_start_frame):int(row.source_end_frame) + 1,
                            carbon,
                        ]
                    )
                )
                events.at[index, "destination_endpoint_q4_median"] = float(
                    np.nanmedian(
                        q4_core[
                            int(row.destination_start_frame):int(row.destination_end_frame) + 1,
                            carbon,
                        ]
                    )
                )
            events = events.sort_values(
                ["center_time_ps", "carbon_local_index", "event_kind"]
            ).reset_index(drop=True)

        events.to_csv(output, index=False, compression="gzip")
        pd.DataFrame(funnel).to_csv(
            funnel_output, index=False, compression="gzip"
        )
        counts = Counter(events.event_context.astype(str)) if len(events) else Counter()
        return {
            "ok": True,
            "surface": surface,
            "replicate": replicate,
            "event_file": str(output.resolve()),
            "funnel_file": str(funnel_output.resolve()),
            "event_count": int(len(events)),
            **{f"count_{key.lower()}": int(value) for key, value in counts.items()},
        }
    except Exception as exc:
        return {
            "ok": False,
            "surface": task.get("surface"),
            "replicate": task.get("replicate"),
            "error": f"{type(exc).__name__}: {exc}",
            "traceback": traceback.format_exc(),
        }


def _summarize_funnel(
    funnel: pd.DataFrame,
    output_dir: Path,
    config: dict,
) -> pd.DataFrame:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    if len(funnel):
        for (surface, replicate, context), group in funnel.groupby(
            ["surface", "replicate", "event_context"], sort=False
        ):
            gap = group.gap_qualified.astype(bool)
            registration = group.registration_qualified.astype(bool)
            displacement = group.displacement_qualified.astype(bool)
            rows.append({
                "surface": surface,
                "replicate": replicate,
                "event_context": context,
                "same_motif_endpoint_pairs": int(len(group)),
                "gap_qualified_pairs": int(gap.sum()),
                "registration_qualified_pairs": int(
                    (gap & registration).sum()
                ),
                "displacement_qualified_pairs": int(
                    (gap & registration & displacement).sum()
                ),
                "subsurface_displacement_qualified_pairs": int(
                    (
                        gap & registration & displacement
                        & group.subsurface_event.astype(bool)
                    ).sum()
                ),
            })
    table = pd.DataFrame(rows)
    table.to_csv(
        output_dir / "transport_detection_funnel_by_replicate.csv",
        index=False,
    )
    if len(table):
        surface = (
            table.groupby(
                ["surface", "event_context"], as_index=False
            )
            .agg({
                "same_motif_endpoint_pairs": "sum",
                "gap_qualified_pairs": "sum",
                "registration_qualified_pairs": "sum",
                "displacement_qualified_pairs": "sum",
                "subsurface_displacement_qualified_pairs": "sum",
            })
        )
    else:
        surface = pd.DataFrame()
    surface.to_csv(
        output_dir / "transport_detection_funnel_by_surface.csv",
        index=False,
    )

    sensitivity_rows = []
    if len(funnel):
        quality = config["transport_quality"]
        minimum_frames = int(quality["minimum_valid_endpoint_frames"])
        displacement_threshold = float(
            config["transport"]["registered_displacement_primary_A"]
        )
        for (
            surface_name,
            replicate,
            context,
        ), group in funnel.groupby(
            ["surface", "replicate", "event_context"], sort=False
        ):
            for fit_fraction in quality[
                "endpoint_fit_ok_fraction_sensitivity"
            ]:
                for fit_rms in quality[
                    "endpoint_fit_rms_sensitivity_A"
                ]:
                    registration = (
                        (group.source_valid_registered_frames >= minimum_frames)
                        & (
                            group.destination_valid_registered_frames
                            >= minimum_frames
                        )
                        & (
                            group.source_endpoint_fit_ok_fraction
                            >= float(fit_fraction) - 1e-12
                        )
                        & (
                            group.destination_endpoint_fit_ok_fraction
                            >= float(fit_fraction) - 1e-12
                        )
                        & (
                            group.source_endpoint_fit_rms_median_A
                            <= float(fit_rms) + 1e-12
                        )
                        & (
                            group.destination_endpoint_fit_rms_median_A
                            <= float(fit_rms) + 1e-12
                        )
                    )
                    accepted = (
                        group.gap_qualified.astype(bool)
                        & registration
                        & np.isfinite(group.registered_displacement_A)
                        & (
                            group.registered_displacement_A
                            >= displacement_threshold - 1e-12
                        )
                    )
                    sensitivity_rows.append({
                        "surface": surface_name,
                        "replicate": replicate,
                        "event_context": context,
                        "endpoint_fit_ok_fraction_threshold": float(
                            fit_fraction
                        ),
                        "endpoint_fit_rms_max_A": float(fit_rms),
                        "registration_qualified_transport_count": int(
                            accepted.sum()
                        ),
                        "subsurface_registration_qualified_transport_count": int(
                            (
                                accepted
                                & group.subsurface_event.astype(bool)
                            ).sum()
                        ),
                    })
    sensitivity = pd.DataFrame(sensitivity_rows)
    sensitivity.to_csv(
        output_dir
        / "transport_registration_sensitivity_by_replicate.csv",
        index=False,
    )
    if len(sensitivity):
        surface_sensitivity = (
            sensitivity.groupby(
                [
                    "surface",
                    "event_context",
                    "endpoint_fit_ok_fraction_threshold",
                    "endpoint_fit_rms_max_A",
                ],
                as_index=False,
            )
            .agg(
                replicate_mean_transport_count=(
                    "registration_qualified_transport_count", "mean"
                ),
                total_transport_count=(
                    "registration_qualified_transport_count", "sum"
                ),
                replicate_mean_subsurface_count=(
                    "subsurface_registration_qualified_transport_count",
                    "mean",
                ),
                total_subsurface_count=(
                    "subsurface_registration_qualified_transport_count",
                    "sum",
                ),
                replicate_support=(
                    "replicate", "nunique"
                ),
            )
        )
    else:
        surface_sensitivity = pd.DataFrame()
    surface_sensitivity.to_csv(
        output_dir / "transport_registration_sensitivity_by_surface.csv",
        index=False,
    )
    return table


def run_event_reanalysis(
    descriptor_dir: Path,
    sidecar_dir: Path,
    endpoint_graph_dir: Path,
    registered_coordinate_dir: Path,
    output_dir: Path,
    config: dict,
    workers: int = 30,
) -> dict[str, Any]:
    output_dir = Path(output_dir)
    partitions = output_dir / "partitions"
    partitions.mkdir(parents=True, exist_ok=True)
    tasks = []
    for surface, replicate in CASES:
        tasks.append({
            "surface": surface,
            "replicate": replicate,
            "descriptor": str(Path(descriptor_dir) / f"{surface}__{replicate}.h5"),
            "sidecar": str(Path(sidecar_dir) / f"{surface}__{replicate}__core_topology.h5"),
            "endpoint_cache": str(
                Path(endpoint_graph_dir) / f"{surface}__{replicate}__endpoint_graph.h5"
            ),
            "assignment_file": str(
                Path(registered_coordinate_dir)
                / f"{surface}__{replicate}__registered.h5"
            ),
            "output": str(
                partitions / f"{surface}__{replicate}__path_gateway_events.csv.gz"
            ),
            "funnel_output": str(
                partitions / f"{surface}__{replicate}__transport_funnel.csv.gz"
            ),
            "config": config,
        })
    rows = []
    with cf.ProcessPoolExecutor(max_workers=min(max(1, int(workers)), len(tasks))) as pool:
        future_map = {pool.submit(_worker, task): task for task in tasks}
        for future in cf.as_completed(future_map):
            task = future_map[future]
            result = future.result()
            rows.append(result)
            print(
                f"[endpoint events] {task['surface']} {task['replicate']} "
                f"ok={result.get('ok')}",
                flush=True,
            )
    manifest = pd.DataFrame(rows).sort_values(["surface", "replicate"]).reset_index(drop=True)
    manifest.to_csv(output_dir / "event_partition_manifest.csv", index=False)
    failures = manifest[~manifest.ok.astype(bool)]
    if len(failures):
        failures.to_json(output_dir / "EVENT_ERRORS.json", orient="records", indent=2)
        raise RuntimeError(f"{len(failures)} path-reconstruction layer event partitions failed")

    event_tables = [safe_read_csv(Path(row.event_file)) for row in manifest.itertuples(index=False)]
    events = pd.concat(event_tables, ignore_index=True) if event_tables else pd.DataFrame()
    events.to_csv(
        output_dir / "path_gateway_destination_core_events.csv.gz",
        index=False,
        compression="gzip",
    )
    funnel_tables = [
        safe_read_csv(Path(row.funnel_file)) for row in manifest.itertuples(index=False)
    ]
    funnel = pd.concat(funnel_tables, ignore_index=True) if funnel_tables else pd.DataFrame()
    funnel.to_csv(
        output_dir / "transport_detection_funnel.csv.gz",
        index=False,
        compression="gzip",
    )
    _summarize_funnel(funnel, output_dir, config)
    result = _summaries(events, config, output_dir)
    result["successful_cases"] = int(manifest.ok.sum())
    result["direct_O_to_O_all_depth_count"] = int(
        (events.event_context == "O_TO_O_TRANSPORT").sum()
    ) if len(events) else 0
    result["legacy_candidate_event_dependency"] = False
    return result
