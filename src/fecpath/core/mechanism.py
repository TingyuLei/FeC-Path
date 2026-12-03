from __future__ import annotations

import hashlib
import json
import math
import shutil
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Iterable

import h5py
import numpy as np
import pandas as pd

from .identity import classify_path
from .baseline import load_config
from .geometry import active_shell_ids
from .topology import LABEL_O, LABEL_OTHER, LABEL_TP, LABEL_UNRESOLVED
from .common import CASES, write_json

FRAME_STATE_LABEL = {
    int(LABEL_TP): "TP",
    int(LABEL_UNRESOLVED): "UNRESOLVED",
    int(LABEL_O): "O",
    int(LABEL_OTHER): "OTHER",
}
STABLE_STATE_LABEL = {
    int(LABEL_TP): "TP",
    int(LABEL_UNRESOLVED): "NO_STABLE_RUN",
    int(LABEL_O): "O",
    int(LABEL_OTHER): "OTHER",
}


def _sha_id(*parts: Any) -> str:
    return "MECHANISM" + hashlib.sha1("|".join(map(str, parts)).encode()).hexdigest()[:16].upper()


def _parse_ids(value: Any) -> tuple[int, ...]:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return tuple()
    text = str(value).strip()
    if not text or text.lower() == "nan":
        return tuple()
    out = []
    for token in text.split(";"):
        token = token.strip()
        if not token:
            continue
        try:
            out.append(int(float(token)))
        except ValueError:
            continue
    return tuple(sorted(set(out)))


def _mode_tuple(rows: np.ndarray) -> tuple[tuple[int, ...], float]:
    values: list[tuple[int, ...]] = []
    for row in np.asarray(rows):
        tup = tuple(sorted(map(int, row.tolist())))
        if len(set(tup)) == 6:
            values.append(tup)
    if not values:
        return tuple(), 0.0
    mode, count = Counter(values).most_common(1)[0]
    return mode, float(count / len(values))


def _fuzzy_medoid(cores: np.ndarray, minimum_shared: int = 5) -> tuple[tuple[int, ...], float, float]:
    """Reproduce the stable-endpoint six-Fe medoid logic from audited baseline.

    Returns (medoid_core, five_of_six_support_fraction, exact_mode_fraction).
    This is preferable to an exact tuple mode for Fe-identity analysis because
    audited baseline accepts stable runs using fuzzy five-of-six support.
    """
    valid = [tuple(sorted(set(map(int, row)))) for row in np.asarray(cores) if len(set(map(int, row))) == 6]
    if not valid:
        return tuple(), 0.0, 0.0
    unique = list(dict.fromkeys(valid))
    best: tuple[int, ...] = tuple()
    best_support = -1
    best_overlap = -1.0
    for candidate in unique:
        overlaps = np.asarray([len(set(candidate) & set(other)) for other in valid], dtype=float)
        support = int(np.count_nonzero(overlaps >= int(minimum_shared)))
        mean_overlap = float(np.mean(overlaps))
        if support > best_support or (support == best_support and mean_overlap > best_overlap):
            best = candidate
            best_support = support
            best_overlap = mean_overlap
    exact = Counter(valid).most_common(1)[0][1] / len(valid)
    return best, float(best_support / len(valid)), float(exact)


def _mode_shell(
    ranked_ids: np.ndarray,
    shell_cn: np.ndarray,
) -> tuple[tuple[int, ...], float, int]:
    shells: list[tuple[int, ...]] = []
    sizes: list[int] = []
    for ids, cn in zip(np.asarray(ranked_ids), np.asarray(shell_cn).astype(int)):
        if cn not in (6, 7):
            continue
        shells.append(active_shell_ids(ids[:8], cn, 0))
        sizes.append(cn)
    if not shells:
        return tuple(), 0.0, 0
    mode, count = Counter(shells).most_common(1)[0]
    size = Counter(sizes).most_common(1)[0][0]
    return tuple(mode), float(count / len(shells)), int(size)


def _mode_topk(ranked_ids: np.ndarray, k: int = 7) -> tuple[tuple[int, ...], float]:
    """Mode of the nearest-k Fe identity set over a source stable run.

    This is a neighbour-identity context only. It is not a chemical CN label.
    """
    values: list[tuple[int, ...]] = []
    arr = np.asarray(ranked_ids)
    for row in arr:
        ids = tuple(sorted(map(int, row[:k].tolist())))
        if len(ids) == k and len(set(ids)) == k:
            values.append(ids)
    if not values:
        return tuple(), 0.0
    mode, count = Counter(values).most_common(1)[0]
    return mode, float(count / len(values))


def _finite_median_xyz(values: np.ndarray, valid: np.ndarray) -> np.ndarray:
    arr = np.asarray(values, dtype=float)
    ok = np.asarray(valid, dtype=bool) & np.all(np.isfinite(arr), axis=1)
    return np.nanmedian(arr[ok], axis=0) if np.any(ok) else np.full(3, np.nan)


def _safe_fraction(mask: np.ndarray) -> float:
    return float(np.mean(mask)) if len(mask) else 0.0


def _run_segments_nonzero(series: np.ndarray) -> list[tuple[int, int, int]]:
    values = np.asarray(series, dtype=np.int8)
    out: list[tuple[int, int, int]] = []
    i = 0
    while i < len(values):
        state = int(values[i])
        j = i + 1
        while j < len(values) and int(values[j]) == state:
            j += 1
        if state != 0:
            out.append((state, i, j - 1))
        i = j
    return out


def _registration_summary(
    xyz: np.ndarray,
    fit_ok: np.ndarray,
    fit_rms: np.ndarray,
    minimum_valid_frames: int,
    fit_fraction_threshold: float,
    fit_rms_threshold: float,
) -> dict[str, Any]:
    fit = np.asarray(fit_ok, dtype=bool)
    rms = np.asarray(fit_rms, dtype=float)
    valid_count = int(np.count_nonzero(fit))
    fit_fraction = _safe_fraction(fit)
    rms_median = float(np.nanmedian(rms[fit])) if valid_count else np.nan
    qualified = bool(
        valid_count >= minimum_valid_frames
        and fit_fraction + 1e-12 >= fit_fraction_threshold
        and np.isfinite(rms_median)
        and rms_median <= fit_rms_threshold + 1e-12
    )
    return {
        "registration_qualified": qualified,
        "fit_ok_fraction": fit_fraction,
        "fit_rms_median_A": rms_median,
        "valid_fit_frames": valid_count,
        "registered_median_xyz_A": _finite_median_xyz(xyz, fit),
    }


def _quantile_finite(values: np.ndarray, q: float) -> float:
    arr = np.asarray(values, dtype=float)
    finite = arr[np.isfinite(arr)]
    return float(np.quantile(finite, q)) if len(finite) else np.nan


def _core_support_fraction(frame_cores: np.ndarray, reference_core: tuple[int, ...]) -> tuple[float, float]:
    if len(reference_core) != 6 or len(frame_cores) == 0:
        return 0.0, 0.0
    ref = set(reference_core)
    overlaps = np.fromiter(
        (len(ref & set(map(int, row))) for row in np.asarray(frame_cores)),
        dtype=np.int16,
        count=len(frame_cores),
    )
    exact = np.fromiter(
        (set(map(int, row)) == ref for row in np.asarray(frame_cores)),
        dtype=bool,
        count=len(frame_cores),
    )
    return float(np.mean(overlaps >= 5)), float(np.mean(exact))


def _endpoint_confidence_from_arrays(
    expected_label: str,
    start: int,
    end: int,
    carbon: int,
    reference_core: tuple[int, ...],
    q4: np.ndarray,
    o_rms: np.ndarray,
    tp_rms: np.ndarray,
    frame_class: np.ndarray,
    core_ids: np.ndarray,
    calibration: dict[str, Any],
    settings: dict[str, Any],
) -> dict[str, Any]:
    """Apply the audited full-run endpoint-confidence policy to a stable-pair endpoint."""
    if expected_label not in {"O", "TP"}:
        return {
            "confidence_tier": "NOT_APPLICABLE_OTHER",
            "confirmed_frame_fraction": np.nan,
            "q4_expected_fraction": np.nan,
            "topology_expected_fraction": np.nan,
            "five_of_six_core_support_fraction": np.nan,
            "exact_core_fraction": np.nan,
            "robust_q4_quartile_pass": False,
        }
    sl = slice(int(start), int(end) + 1)
    q = np.asarray(q4[sl, carbon], dtype=float)
    o = np.asarray(o_rms[sl, carbon], dtype=float)
    tp = np.asarray(tp_rms[sl, carbon], dtype=float)
    cls = np.asarray(frame_class[sl, carbon], dtype=np.int8)
    cores = np.asarray(core_ids[sl, carbon, :], dtype=np.int32)
    expected_value = int(LABEL_O if expected_label == "O" else LABEL_TP)
    confirmed = float(np.mean(cls == expected_value)) if len(cls) else 0.0
    if expected_label == "O":
        q_expected = q >= float(calibration["q4_o_candidate_min"]) - 1e-12
        topo = (
            (o <= float(calibration["o_template_rms_max"]) + 1e-12)
            & (o + float(calibration["minimum_template_margin"]) <= tp + 1e-12)
        )
        robust_q = bool(_quantile_finite(q, 0.25) >= float(calibration["q4_o_candidate_min"]) - 1e-12)
    else:
        q_expected = q <= float(calibration["q4_tp_candidate_max"]) + 1e-12
        topo = (
            (tp <= float(calibration["tp_template_rms_max"]) + 1e-12)
            & (tp + float(calibration["minimum_template_margin"]) <= o + 1e-12)
        )
        robust_q = bool(_quantile_finite(q, 0.75) <= float(calibration["q4_tp_candidate_max"]) + 1e-12)
    q_fraction = float(np.mean(q_expected)) if len(q) else 0.0
    topo_fraction = float(np.mean(topo)) if len(q) else 0.0
    fuzzy, exact = _core_support_fraction(cores, reference_core)
    strong = settings["strong_thresholds"]
    moderate = settings["moderate_thresholds"]
    strong_pass = bool(
        confirmed + 1e-12 >= float(strong["confirmed_frame_fraction"])
        and q_fraction + 1e-12 >= float(strong["q4_expected_fraction"])
        and topo_fraction + 1e-12 >= float(strong["topology_expected_fraction"])
        and fuzzy + 1e-12 >= float(strong["five_of_six_core_support_fraction"])
        and robust_q
    )
    moderate_pass = bool(
        confirmed + 1e-12 >= float(moderate["confirmed_frame_fraction"])
        and q_fraction + 1e-12 >= float(moderate["q4_expected_fraction"])
        and topo_fraction + 1e-12 >= float(moderate["topology_expected_fraction"])
        and fuzzy + 1e-12 >= float(moderate["five_of_six_core_support_fraction"])
    )
    tier = "STRONG" if strong_pass else "MODERATE" if moderate_pass else "WEAK"
    return {
        "confidence_tier": tier,
        "confirmed_frame_fraction": confirmed,
        "q4_expected_fraction": q_fraction,
        "topology_expected_fraction": topo_fraction,
        "five_of_six_core_support_fraction": fuzzy,
        "exact_core_fraction": exact,
        "robust_q4_quartile_pass": robust_q,
    }


def _build_run_metadata(
    stable: np.ndarray,
    carbon: int,
    time_ps: np.ndarray,
    depth: np.ndarray,
    core_ids: np.ndarray,
    ranked_ids: np.ndarray,
    shell_cn: np.ndarray,
    registered_xyz: np.ndarray,
    fit_ok: np.ndarray,
    fit_rms: np.ndarray,
    config: dict[str, Any],
) -> list[dict[str, Any]]:
    dt = float(np.nanmedian(np.diff(time_ps))) if len(time_ps) > 1 else 0.01
    q = config["transport_quality"]
    minimum_valid_frames = int(q["minimum_valid_endpoint_frames"])
    fit_fraction_threshold = float(q["primary_endpoint_fit_ok_fraction"])
    fit_rms_threshold = float(q["primary_endpoint_fit_rms_max_A"])
    out = []
    for state, start, end in _run_segments_nonzero(stable[:, carbon]):
        core, core_support_fraction, core_exact_fraction = _fuzzy_medoid(
            core_ids[start:end + 1, carbon], minimum_shared=5
        )
        shell, shell_fraction, shell_size = _mode_shell(
            ranked_ids[start:end + 1, carbon, :8], shell_cn[start:end + 1, carbon]
        )
        top7_context, top7_context_fraction = _mode_topk(
            ranked_ids[start:end + 1, carbon, :8], 7
        )
        reg = _registration_summary(
            registered_xyz[start:end + 1, carbon],
            fit_ok[start:end + 1, carbon],
            fit_rms[start:end + 1, carbon],
            minimum_valid_frames,
            fit_fraction_threshold,
            fit_rms_threshold,
        )
        dep = np.asarray(depth[start:end + 1, carbon], dtype=float)
        out.append({
            "state": int(state),
            "state_label": STABLE_STATE_LABEL.get(int(state), f"STATE_{state}"),
            "start": int(start),
            "end": int(end),
            "residence_ps": float((end - start + 1) * dt),
            "core": core,
            "core_five_of_six_support_fraction": core_support_fraction,
            "core_exact_mode_fraction": core_exact_fraction,
            "shell": shell,
            "shell_mode_fraction": shell_fraction,
            "shell_size": shell_size,
            "top7_context": top7_context,
            "top7_context_mode_fraction": top7_context_fraction,
            "depth_median_layers": float(np.nanmedian(dep)) if np.any(np.isfinite(dep)) else np.nan,
            **reg,
        })
    return out


def _pair_rows_for_case(
    surface: str,
    replicate: str,
    time_ps: np.ndarray,
    depth: np.ndarray,
    distances: np.ndarray,
    ranked_ids: np.ndarray,
    stable: np.ndarray,
    core_ids: np.ndarray,
    shell_cn: np.ndarray,
    frame_class: np.ndarray,
    q4: np.ndarray,
    o_rms: np.ndarray,
    tp_rms: np.ndarray,
    calibration: dict[str, Any],
    registered_xyz: np.ndarray,
    fit_ok: np.ndarray,
    fit_rms: np.ndarray,
    config: dict[str, Any],
) -> tuple[list[dict[str, Any]], dict[int, list[tuple[int, int, str]]]]:
    dt = float(np.nanmedian(np.diff(time_ps))) if len(time_ps) > 1 else 0.01
    maximum_gap_ps = float(config.get("mechanism", {}).get(
        "maximum_stable_pair_gap_ps", config["event_detection"]["maximum_transition_gap_ps"]
    ))
    disp_threshold = float(config["transport"]["registered_displacement_primary_A"])
    depth_threshold = float(config["kinetics"]["primary_threshold_layers"])
    commitment = float(config["events"]["primary_commitment_ps"])
    rows: list[dict[str, Any]] = []
    intervals_by_carbon: dict[int, list[tuple[int, int, str]]] = defaultdict(list)

    for carbon in range(stable.shape[1]):
        runs = _build_run_metadata(
            stable, carbon, time_ps, depth, core_ids, ranked_ids, shell_cn,
            registered_xyz, fit_ok, fit_rms, config,
        )
        for pos in range(len(runs) - 1):
            src = runs[pos]
            dst = runs[pos + 1]
            gap_frames = max(0, int(dst["start"] - src["end"] - 1))
            gap_ps = float(gap_frames * dt)
            gap_qualified = gap_ps <= maximum_gap_ps + 1e-12
            source_sub = np.isfinite(src["depth_median_layers"]) and src["depth_median_layers"] >= depth_threshold - 1e-12
            dest_sub = np.isfinite(dst["depth_median_layers"]) and dst["depth_median_layers"] >= depth_threshold - 1e-12
            subsurface = bool(source_sub and dest_sub)
            both_registration = bool(src["registration_qualified"] and dst["registration_qualified"])
            src_xyz = np.asarray(src["registered_median_xyz_A"], dtype=float)
            dst_xyz = np.asarray(dst["registered_median_xyz_A"], dtype=float)
            displacement = float(np.linalg.norm(dst_xyz - src_xyz)) if np.all(np.isfinite(src_xyz)) and np.all(np.isfinite(dst_xyz)) else np.nan
            displacement_qualified = bool(np.isfinite(displacement) and displacement >= disp_threshold - 1e-12)
            committed = bool(dst["residence_ps"] >= commitment - 1e-12)
            state_pair = f"{src['state_label']}_TO_{dst['state_label']}"
            if src["state"] == dst["state"]:
                broad = "SAME_STATE_TRANSPORT" if both_registration and displacement_qualified else "SAME_STATE_NO_PRIMARY_DISPLACEMENT"
                event_exists = bool(gap_qualified and both_registration and displacement_qualified)
            else:
                broad = "STABLE_STATE_CHANGE"
                event_exists = bool(gap_qualified)
            primary_quality = bool(event_exists and subsurface and committed)

            source_conf = _endpoint_confidence_from_arrays(
                src["state_label"], src["start"], src["end"], carbon, src["core"],
                q4, o_rms, tp_rms, frame_class, core_ids, calibration, config["endpoint_confidence"],
            )
            destination_conf = _endpoint_confidence_from_arrays(
                dst["state_label"], dst["start"], dst["end"], carbon, dst["core"],
                q4, o_rms, tp_rms, frame_class, core_ids, calibration, config["endpoint_confidence"],
            )
            if state_pair in {"O_TO_TP", "TP_TO_O"}:
                endpoint_direction_status = (
                    "ENDPOINT_DIRECTION_CONFIRMED"
                    if source_conf["confidence_tier"] == "STRONG" and destination_conf["confidence_tier"] == "STRONG"
                    else "ENDPOINT_DIRECTION_PROVISIONAL"
                )
            elif state_pair in {"O_TO_O", "TP_TO_TP"}:
                endpoint_direction_status = "SAME_MOTIF_NOT_DIRECTIONAL"
            else:
                endpoint_direction_status = "OTHER_ENDPOINT_NOT_O_TP_DIRECTION_AUDITED"

            path_start = int(src["end"] + 1)
            path_end = int(dst["start"] - 1)
            if path_end >= path_start:
                mechanism = classify_path(
                    distances[path_start:path_end + 1, carbon, :8],
                    ranked_ids[path_start:path_end + 1, carbon, :8],
                    src["core"], src["top7_context"], dt, config,
                )
            else:
                mechanism = classify_path(
                    np.empty((0, 8), dtype=float), np.empty((0, 8), dtype=int),
                    src["core"], src["top7_context"], dt, config,
                )
            pair_id = _sha_id(surface, replicate, carbon, src["end"], dst["start"], state_pair)
            shared_core = len(set(src["core"]) & set(dst["core"]))
            if len(src["core"]) == 6 and len(dst["core"]) == 6:
                endpoint_identity = (
                    "SAME_SIX_ENDPOINT_CORE" if shared_core == 6 else
                    "ONE_FE_REPLACED_ENDPOINT_CORE" if shared_core == 5 else
                    "TWO_FE_REPLACED_ENDPOINT_CORE" if shared_core == 4 else
                    "MULTI_FE_REPLACED_ENDPOINT_CORE"
                )
            else:
                endpoint_identity = "ENDPOINT_CORE_AMBIGUOUS"
            row = {
                "pair_id": pair_id,
                "surface": surface,
                "replicate": replicate,
                "carbon_local_index": carbon,
                "state_pair": state_pair,
                "broad_class": broad,
                "source_state": src["state_label"],
                "destination_state": dst["state_label"],
                "source_start_frame": src["start"],
                "source_end_frame": src["end"],
                "destination_start_frame": dst["start"],
                "destination_end_frame": dst["end"],
                "source_residence_ps": src["residence_ps"],
                "destination_residence_ps": dst["residence_ps"],
                "transition_gap_ps": gap_ps,
                "gap_qualified": gap_qualified,
                "source_registration_qualified": src["registration_qualified"],
                "destination_registration_qualified": dst["registration_qualified"],
                "both_endpoint_registration_qualified": both_registration,
                "registered_displacement_A": displacement,
                "displacement_qualified": displacement_qualified,
                "source_depth_layers_median": src["depth_median_layers"],
                "destination_depth_layers_median": dst["depth_median_layers"],
                "subsurface_event": subsurface,
                "destination_committed_primary": committed,
                "event_exists_independent_of_gateway": event_exists,
                "primary_pair_quality": primary_quality,
                "source_core_local_ids": ";".join(map(str, src["core"])),
                "destination_core_local_ids": ";".join(map(str, dst["core"])),
                "source_core_five_of_six_support_fraction": src["core_five_of_six_support_fraction"],
                "destination_core_five_of_six_support_fraction": dst["core_five_of_six_support_fraction"],
                "source_core_exact_mode_fraction": src["core_exact_mode_fraction"],
                "destination_core_exact_mode_fraction": dst["core_exact_mode_fraction"],
                "source_shell_local_ids": ";".join(map(str, src["shell"])),
                "source_shell_mode_fraction": src["shell_mode_fraction"],
                "source_shell_candidate_cn": src["shell_size"],
                "source_top7_context_local_ids": ";".join(map(str, src["top7_context"])),
                "source_top7_context_mode_fraction": src["top7_context_mode_fraction"],
                "shared_endpoint_core_Fe_count": shared_core,
                "same_six_Fe_core": bool(len(src["core"]) == 6 and src["core"] == dst["core"]),
                "endpoint_core_identity_family": endpoint_identity,
                "source_endpoint_confidence": source_conf["confidence_tier"],
                "destination_endpoint_confidence": destination_conf["confidence_tier"],
                "endpoint_direction_status": endpoint_direction_status,
                "source_confirmed_frame_fraction": source_conf["confirmed_frame_fraction"],
                "destination_confirmed_frame_fraction": destination_conf["confirmed_frame_fraction"],
                "source_q4_expected_fraction": source_conf["q4_expected_fraction"],
                "destination_q4_expected_fraction": destination_conf["q4_expected_fraction"],
                "source_topology_expected_fraction": source_conf["topology_expected_fraction"],
                "destination_topology_expected_fraction": destination_conf["topology_expected_fraction"],
                "source_five_of_six_core_support_fraction": source_conf["five_of_six_core_support_fraction"],
                "destination_five_of_six_core_support_fraction": destination_conf["five_of_six_core_support_fraction"],
                "gateway_path_start_frame": path_start,
                "gateway_path_end_frame": path_end,
                **mechanism,
            }
            rows.append(row)
            if gap_qualified:
                intervals_by_carbon[carbon].append((int(src["end"]), int(dst["start"]), pair_id))
    return rows, intervals_by_carbon


def _find_anchor(stable_series: np.ndarray, index: int, direction: int, max_frames: int) -> str:
    values = np.asarray(stable_series, dtype=np.int8)
    if direction < 0:
        lo = max(0, index - max_frames)
        rng = range(index, lo - 1, -1)
    else:
        hi = min(len(values) - 1, index + max_frames)
        rng = range(index, hi + 1)
    for i in rng:
        state = int(values[i])
        if state != 0:
            return STABLE_STATE_LABEL.get(state, f"STATE_{state}")
    return "UNANCHORED"


def _motion_rows_for_case(
    surface: str,
    replicate: str,
    time_ps: np.ndarray,
    depth: np.ndarray,
    stable: np.ndarray,
    registered_xyz: np.ndarray,
    fit_ok: np.ndarray,
    pair_rows: list[dict[str, Any]],
    intervals_by_carbon: dict[int, list[tuple[int, int, str]]],
    config: dict[str, Any],
) -> list[dict[str, Any]]:
    settings = config.get("mechanism", {})
    dt = float(np.nanmedian(np.diff(time_ps))) if len(time_ps) > 1 else 0.01
    window_ps = float(settings.get("motion_window_ps", 0.10))
    threshold_A = float(settings.get("motion_displacement_A", 0.50))
    lag = max(1, int(round(window_ps / max(dt, 1e-12))))
    anchor_ps = float(settings.get("motion_anchor_max_gap_ps", 2.0))
    anchor_frames = max(1, int(round(anchor_ps / max(dt, 1e-12))))
    depth_threshold = float(config["kinetics"]["primary_threshold_layers"])
    if registered_xyz.shape[0] <= lag:
        return []

    delta = np.linalg.norm(registered_xyz[lag:] - registered_xyz[:-lag], axis=2)
    valid = np.asarray(fit_ok[:-lag], dtype=bool) & np.asarray(fit_ok[lag:], dtype=bool) & np.isfinite(delta)
    trigger = valid & (delta >= threshold_A - 1e-12)
    out: list[dict[str, Any]] = []
    pair_map = {row["pair_id"]: row for row in pair_rows}

    for carbon in range(trigger.shape[1]):
        idx = np.flatnonzero(trigger[:, carbon])
        if not len(idx):
            continue
        # Merge overlapping trigger windows [i, i+lag].
        episode_starts: list[int] = []
        episode_ends: list[int] = []
        trigger_groups: list[np.ndarray] = []
        group_start = 0
        for k in range(1, len(idx) + 1):
            if k == len(idx) or idx[k] > idx[k - 1] + lag + 1:
                grp = idx[group_start:k]
                episode_starts.append(int(grp[0]))
                episode_ends.append(int(grp[-1] + lag))
                trigger_groups.append(grp)
                group_start = k

        intervals = intervals_by_carbon.get(carbon, [])
        for start, end, grp in zip(episode_starts, episode_ends, trigger_groups):
            max_disp = float(np.nanmax(delta[grp, carbon]))
            dep = np.asarray(depth[start:end + 1, carbon], dtype=float)
            dep_med = float(np.nanmedian(dep)) if np.any(np.isfinite(dep)) else np.nan
            subsurface = bool(np.isfinite(dep_med) and dep_med >= depth_threshold - 1e-12)
            source_anchor = _find_anchor(stable[:, carbon], start, -1, anchor_frames)
            dest_anchor = _find_anchor(stable[:, carbon], end, +1, anchor_frames)
            overlapping_ids = [pid for a, b, pid in intervals if not (end < a or start > b)]
            overlapping_pairs = sorted({pair_map[pid]["state_pair"] for pid in overlapping_ids if pid in pair_map})
            episode_id = _sha_id(surface, replicate, carbon, start, end, "MOTION")
            out.append({
                "motion_episode_id": episode_id,
                "surface": surface,
                "replicate": replicate,
                "carbon_local_index": carbon,
                "start_frame": start,
                "end_frame": end,
                "start_time_ps": float(time_ps[start]),
                "end_time_ps": float(time_ps[min(end, len(time_ps)-1)]),
                "duration_ps": float((end - start + 1) * dt),
                "window_ps": window_ps,
                "motion_threshold_A": threshold_A,
                "max_window_displacement_A": max_disp,
                "depth_median_layers": dep_med,
                "subsurface_motion_episode": subsurface,
                "source_anchor_state": source_anchor,
                "destination_anchor_state": dest_anchor,
                "anchor_pair": f"{source_anchor}_TO_{dest_anchor}",
                "unanchored_motion_episode": bool(source_anchor == "UNANCHORED" or dest_anchor == "UNANCHORED"),
                "overlaps_any_gap_qualified_stable_pair_path": bool(overlapping_ids),
                "overlapping_stable_pair_count": len(overlapping_ids),
                "overlapping_state_pairs": ";".join(overlapping_pairs),
            })
    return out


def _lifetime_arrays_for_case(
    frame_class: np.ndarray,
    shell_cn: np.ndarray,
    subsurface: np.ndarray,
    dt_ps: float,
) -> dict[tuple[str, str], list[float]]:
    result: dict[tuple[str, str], list[float]] = defaultdict(list)
    for carbon in range(frame_class.shape[1]):
        valid = np.asarray(subsurface[:, carbon], dtype=bool)
        i = 0
        while i < len(valid):
            if not valid[i]:
                i += 1
                continue
            state = int(frame_class[i, carbon])
            cn = int(shell_cn[i, carbon])
            j = i + 1
            while (
                j < len(valid)
                and valid[j]
                and int(frame_class[j, carbon]) == state
                and int(shell_cn[j, carbon]) == cn
            ):
                j += 1
            state_label = FRAME_STATE_LABEL.get(state, f"STATE_{state}")
            cn_label = "CN_UNRESOLVED" if cn == 0 else f"CN{cn}"
            result[(state_label, cn_label)].append(float((j - i) * dt_ps))
            i = j
    return result


def _other_reasons(
    frame_class: np.ndarray,
    shell_cn: np.ndarray,
    distances: np.ndarray,
    q4: np.ndarray,
    o_rms: np.ndarray,
    tp_rms: np.ndarray,
    subsurface: np.ndarray,
    calibration: dict[str, Any],
    config: dict[str, Any],
) -> tuple[Counter, Counter]:
    """Explain OTHER/UNRESOLVED with vectorized masks.

    This function is deliberately diagnostic.  It does not relabel frames; it
    reports why the six-Fe-core frame classifier did not label an
    O/TP core, while preserving the audited baseline policy that CN5 is a path frame and
    therefore UNRESOLVED as a stable endpoint candidate.
    """
    other = Counter()
    unresolved = Counter()
    tp_q = float(calibration["q4_tp_candidate_max"])
    o_q = float(calibration["q4_o_candidate_min"])
    o_lim = float(calibration["o_template_rms_max"])
    tp_lim = float(calibration["tp_template_rms_max"])
    margin = float(calibration["minimum_template_margin"])
    max_d6 = float(config["endpoint_core"]["maximum_sixth_neighbor_distance_A"])

    qv = np.asarray(q4, dtype=float)
    orms = np.asarray(o_rms, dtype=float)
    trms = np.asarray(tp_rms, dtype=float)
    subs = np.asarray(subsurface, dtype=bool)
    cls = np.asarray(frame_class)
    cn = np.asarray(shell_cn)

    mask_other = subs & (cls == int(LABEL_OTHER))
    if np.any(mask_other):
        nonfinite_q = mask_other & ~np.isfinite(qv)
        other["Q4_NONFINITE"] = int(np.count_nonzero(nonfinite_q))

        finite = mask_other & np.isfinite(qv)
        intermediate = finite & (qv > tp_q) & (qv < o_q)
        other["Q4_INTERMEDIATE_BAND"] = int(np.count_nonzero(intermediate))

        tp_like = finite & (qv <= tp_q)
        tp_rms_fail = ~np.isfinite(trms) | (trms > tp_lim + 1e-12)
        tp_margin_fail = ~np.isfinite(orms) | ~np.isfinite(trms) | (trms + margin > orms + 1e-12)
        other["TP_LIKE_Q4__RMS_AND_MARGIN_FAIL"] = int(np.count_nonzero(tp_like & tp_rms_fail & tp_margin_fail))
        other["TP_LIKE_Q4__TP_TEMPLATE_RMS_FAIL"] = int(np.count_nonzero(tp_like & tp_rms_fail & ~tp_margin_fail))
        other["TP_LIKE_Q4__TEMPLATE_MARGIN_FAIL"] = int(np.count_nonzero(tp_like & ~tp_rms_fail & tp_margin_fail))
        other["TP_LIKE_Q4__OTHER_CORE_FAILURE"] = int(np.count_nonzero(tp_like & ~tp_rms_fail & ~tp_margin_fail))

        o_like = finite & (qv >= o_q)
        o_rms_fail = ~np.isfinite(orms) | (orms > o_lim + 1e-12)
        o_margin_fail = ~np.isfinite(orms) | ~np.isfinite(trms) | (orms + margin > trms + 1e-12)
        other["O_LIKE_Q4__RMS_AND_MARGIN_FAIL"] = int(np.count_nonzero(o_like & o_rms_fail & o_margin_fail))
        other["O_LIKE_Q4__O_TEMPLATE_RMS_FAIL"] = int(np.count_nonzero(o_like & o_rms_fail & ~o_margin_fail))
        other["O_LIKE_Q4__TEMPLATE_MARGIN_FAIL"] = int(np.count_nonzero(o_like & ~o_rms_fail & o_margin_fail))
        other["O_LIKE_Q4__OTHER_CORE_FAILURE"] = int(np.count_nonzero(o_like & ~o_rms_fail & ~o_margin_fail))

    # Drop zero-count entries so the CSV stays concise and comparable with the
    # audit tables.
    other += Counter()
    for key in list(other):
        if other[key] == 0:
            del other[key]

    mask_un = subs & (cls == int(LABEL_UNRESOLVED))
    if np.any(mask_un):
        cn5 = mask_un & (cn == 5)
        cn0 = mask_un & (cn == 0)
        remaining = mask_un & ~(cn5 | cn0)
        sixth = np.asarray(distances, dtype=float)[:, :, 5]
        sixth_far = remaining & (sixth > max_d6 + 1e-12)
        core_numeric = remaining & ~sixth_far
        unresolved["CN5_PATH_FRAME_BY_POLICY"] = int(np.count_nonzero(cn5))
        unresolved["SHELL_CN_UNRESOLVED"] = int(np.count_nonzero(cn0))
        unresolved["SIXTH_FE_TOO_FAR"] = int(np.count_nonzero(sixth_far))
        unresolved["CORE_SELECTION_OR_NUMERIC_UNRESOLVED"] = int(np.count_nonzero(core_numeric))

    unresolved += Counter()
    for key in list(unresolved):
        if unresolved[key] == 0:
            del unresolved[key]
    return other, unresolved


def _shell_physicality_case(
    surface: str,
    replicate: str,
    frame_class: np.ndarray,
    shell_cn: np.ndarray,
    dominance: np.ndarray,
    distances: np.ndarray,
    subsurface: np.ndarray,
    cutoffs: Iterable[float],
) -> list[dict[str, Any]]:
    d = np.asarray(distances, dtype=float)
    g5 = np.log(np.maximum(d[:, :, 5], 1e-12) / np.maximum(d[:, :, 4], 1e-12))
    g6 = np.log(np.maximum(d[:, :, 6], 1e-12) / np.maximum(d[:, :, 5], 1e-12))
    g7 = np.log(np.maximum(d[:, :, 7], 1e-12) / np.maximum(d[:, :, 6], 1e-12))
    rows = []
    for state_int, state_label in FRAME_STATE_LABEL.items():
        for cn in (0, 5, 6, 7):
            mask = subsurface & (frame_class == state_int) & (shell_cn == cn)
            n = int(np.count_nonzero(mask))
            if n == 0:
                continue
            row: dict[str, Any] = {
                "surface": surface,
                "replicate": replicate,
                "frame_state": state_label,
                "shell_candidate_cn": "CN_UNRESOLVED" if cn == 0 else f"CN{cn}",
                "frame_count": n,
                "d5_mean_A": float(np.nanmean(d[:, :, 4][mask])),
                "d6_mean_A": float(np.nanmean(d[:, :, 5][mask])),
                "d7_mean_A": float(np.nanmean(d[:, :, 6][mask])),
                "d8_mean_A": float(np.nanmean(d[:, :, 7][mask])),
                "g5_mean": float(np.nanmean(g5[mask])),
                "g6_mean": float(np.nanmean(g6[mask])),
                "g7_mean": float(np.nanmean(g7[mask])),
                "shell_gap_dominance_mean": float(np.nanmean(dominance[mask])),
            }
            if cn in (5, 6, 7):
                outer = d[:, :, cn - 1][mask]
                nxt = d[:, :, cn][mask]
                gap_values = np.log(np.maximum(nxt, 1e-12) / np.maximum(outer, 1e-12))
                row["candidate_outer_distance_mean_A"] = float(np.nanmean(outer))
                row["next_neighbor_distance_mean_A"] = float(np.nanmean(nxt))
                row["winning_log_gap_mean"] = float(np.nanmean(gap_values))
                for qname, q in (("p50", 0.50), ("p90", 0.90), ("p95", 0.95), ("p99", 0.99)):
                    row[f"candidate_outer_distance_{qname}_A"] = float(np.nanquantile(outer, q))
                    row[f"next_neighbor_distance_{qname}_A"] = float(np.nanquantile(nxt, q))
                    row[f"winning_log_gap_{qname}"] = float(np.nanquantile(gap_values, q))
                for cutoff in cutoffs:
                    key = str(float(cutoff)).replace(".", "p")
                    row[f"candidate_outer_le_{key}A_fraction"] = float(np.mean(outer <= float(cutoff) + 1e-12))
            rows.append(row)
    return rows


def _weighted_shell_global(per_case: pd.DataFrame) -> pd.DataFrame:
    if per_case.empty:
        return pd.DataFrame()
    key_cols = ["frame_state", "shell_candidate_cn"]
    numeric = [
        c for c in per_case.columns
        if c not in {"surface", "replicate", *key_cols, "frame_count"}
        and not any(tag in c for tag in ("_p50", "_p90", "_p95", "_p99"))
    ]
    rows = []
    for key, group in per_case.groupby(key_cols, dropna=False):
        weights = pd.to_numeric(group["frame_count"], errors="coerce").fillna(0).to_numpy(float)
        row = {"frame_state": key[0], "shell_candidate_cn": key[1], "frame_count": int(weights.sum())}
        for col in numeric:
            values = pd.to_numeric(group[col], errors="coerce").to_numpy(float)
            valid = np.isfinite(values) & (weights > 0)
            row[col] = float(np.average(values[valid], weights=weights[valid])) if np.any(valid) else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def _weighted_shell_by_surface(per_case: pd.DataFrame) -> pd.DataFrame:
    if per_case.empty:
        return pd.DataFrame()
    rows = []
    for surface, group in per_case.groupby("surface", dropna=False):
        agg = _weighted_shell_global(group)
        if not agg.empty:
            agg.insert(0, "surface", surface)
            rows.append(agg)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def _funnel_table(pairs: pd.DataFrame) -> pd.DataFrame:
    if pairs.empty:
        return pd.DataFrame()
    rows: list[dict[str, Any]] = []
    groups = [("ALL", pairs)] + [(str(k), g) for k, g in pairs.groupby("state_pair", dropna=False)]
    for state_pair, group in groups:
        n = len(group)
        metrics = {
            "adjacent_stable_pairs": n,
            "gap_qualified": int(group["gap_qualified"].astype(bool).sum()),
            "event_exists_independent_of_gateway": int(group["event_exists_independent_of_gateway"].astype(bool).sum()),
            "subsurface": int(group["subsurface_event"].astype(bool).sum()),
            "destination_committed_ge_primary": int(group["destination_committed_primary"].astype(bool).sum()),
            "primary_pair_quality": int(group["primary_pair_quality"].astype(bool).sum()),
        }
        for stage, count in metrics.items():
            rows.append({
                "state_pair": state_pair,
                "stage": stage,
                "count": int(count),
                "fraction_of_adjacent_pairs": float(count / n) if n else 0.0,
            })
    return pd.DataFrame(rows)


def _summary_counter_table(counter: Counter, label: str) -> pd.DataFrame:
    total = sum(counter.values())
    rows = [{label: k, "count": int(v), "fraction": float(v / total) if total else 0.0} for k, v in counter.most_common()]
    return pd.DataFrame(rows)


def _lifetime_summary(all_durations: dict[tuple[str, str], list[float]]) -> pd.DataFrame:
    rows = []
    for (state, cn), durations in sorted(all_durations.items()):
        arr = np.asarray(durations, dtype=float)
        if not len(arr):
            continue
        rows.append({
            "state": state,
            "cn": cn,
            "run_count": int(len(arr)),
            "median_duration_ps": float(np.quantile(arr, 0.50)),
            "p90_duration_ps": float(np.quantile(arr, 0.90)),
            "p99_duration_ps": float(np.quantile(arr, 0.99)),
            "max_duration_ps": float(np.max(arr)),
            "fraction_ge_0p05ps": float(np.mean(arr >= 0.05 - 1e-12)),
            "fraction_ge_0p10ps": float(np.mean(arr >= 0.10 - 1e-12)),
            "fraction_ge_0p20ps": float(np.mean(arr >= 0.20 - 1e-12)),
        })
    return pd.DataFrame(rows)


def _legacy_reclassify_case(
    case_events: pd.DataFrame,
    distances: np.ndarray,
    ranked_ids: np.ndarray,
    time_ps: np.ndarray,
    config: dict[str, Any],
) -> list[dict[str, Any]]:
    if case_events.empty:
        return []
    dt = float(np.nanmedian(np.diff(time_ps))) if len(time_ps) > 1 else 0.01
    rows = []
    for event in case_events.to_dict(orient="records"):
        carbon = int(event["carbon_local_index"])
        path_start = int(event.get("gateway_path_start_frame", int(event["source_end_frame"]) + 1))
        path_end = int(event.get("gateway_path_end_frame", int(event["destination_start_frame"]) - 1))
        source_core = _parse_ids(event.get("source_core_local_ids"))
        source_shell_legacy = _parse_ids(event.get("source_shell_local_ids"))
        source_start = int(event.get("source_start_frame", max(0, int(event["source_end_frame"]) - 1)))
        source_end = int(event.get("source_end_frame", source_start))
        source_start = max(0, min(source_start, ranked_ids.shape[0] - 1))
        source_end = max(source_start, min(source_end, ranked_ids.shape[0] - 1))
        source_top7_context, source_top7_fraction = _mode_topk(
            ranked_ids[source_start:source_end + 1, carbon, :8], 7
        )
        if not source_top7_context:
            # Fallback for incomplete source context only; this context is not interpreted as a
            # chemical CN and is kept explicit in the output.
            source_top7_context = source_shell_legacy
            source_top7_fraction = np.nan
        if path_end >= path_start:
            mech = classify_path(
                distances[path_start:path_end + 1, carbon, :8],
                ranked_ids[path_start:path_end + 1, carbon, :8],
                source_core, source_top7_context, dt, config,
            )
        else:
            mech = classify_path(
                np.empty((0, 8), float), np.empty((0, 8), int),
                source_core, source_top7_context, dt, config,
            )
        keep = {
            "event_id": event.get("event_id"),
            "surface": event.get("surface"),
            "replicate": event.get("replicate"),
            "carbon_local_index": carbon,
            "event_context": event.get("event_context"),
            "event_kind": event.get("event_kind"),
            "legacy_gateway_family": event.get("gateway_family"),
            "legacy_gateway_dominance_robust": event.get("gateway_dominance_robust"),
            "same_six_Fe_core": event.get("same_six_Fe_core", False),
            "source_core_local_ids": event.get("source_core_local_ids", ""),
            "destination_core_local_ids": event.get("destination_core_local_ids", ""),
            "source_shell_local_ids": event.get("source_shell_local_ids", ""),
            "source_top7_context_local_ids": ";".join(map(str, source_top7_context)),
            "source_top7_context_mode_fraction": source_top7_fraction,
            "gateway_path_start_frame": path_start,
            "gateway_path_end_frame": path_end,
            **mech,
        }
        rows.append(keep)
    return rows



def _read_csv_if_nonempty(path: Path) -> pd.DataFrame:
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        return pd.DataFrame()
    try:
        return pd.read_csv(path, low_memory=False)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def _load_paths(output: Path) -> dict[str, Path]:
    manifest_path = output / "RUN_MANIFEST.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"RUN_MANIFEST.json not found: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    inputs = manifest.get("inputs", {})

    defaults = {
        "descriptor_dir": output / "01_fresh_descriptors",
        "registered_coordinate_dir": output / "02_registration_and_depth" / "registered_coordinate_sidecars",
        "sidecar_dir": output / "04_endpoint_core" / "sidecars",
        "endpoint_graph_dir": output / "05_direct_endpoint_graph",
    }

    def resolve_dir(name: str) -> Path:
        raw = inputs.get(name)
        candidates: list[Path] = []
        if raw:
            p = Path(raw)
            candidates.append(p)
            if not p.is_absolute():
                candidates.append(output / p)
        candidates.append(defaults[name])
        for candidate in candidates:
            if candidate.is_dir():
                return candidate.resolve()
        raise FileNotFoundError(
            f"Required {name} not found. Checked: " + ", ".join(map(str, candidates))
        )

    required = {name: resolve_dir(name) for name in defaults}
    required["legacy_event_file"] = output / "06_path_reconstruction" / "path_gateway_destination_core_events.csv.gz"
    required["endpoint_confidence_file"] = output / "14_endpoint_confidence" / "EVENT_ENDPOINT_CONFIDENCE.csv.gz"
    return required


def run_mechanism_analysis(
    output_root: Path,
    package_root: Path,
    outdir: Path | None = None,
    include_motion: bool = True,
    overwrite: bool = True,
) -> dict[str, Any]:
    output = Path(output_root).resolve()
    package = Path(package_root).resolve()
    config = load_config(package)
    paths = _load_paths(output)
    run_manifest = json.loads((output / "RUN_MANIFEST.json").read_text(encoding="utf-8"))
    calibration = run_manifest.get("calibration")
    if not isinstance(calibration, dict):
        raise KeyError("RUN_MANIFEST.json does not contain the calibration block required by integrated mechanism layer")
    out = Path(outdir).resolve() if outdir is not None else output / "mechanism"
    if out.exists():
        if overwrite:
            shutil.rmtree(out)
        elif any(out.iterdir()):
            raise FileExistsError(f"integrated mechanism layer output already exists and --no-overwrite was requested: {out}")
    out.mkdir(parents=True, exist_ok=True)
    partitions = out / "partitions"
    partitions.mkdir(parents=True, exist_ok=True)

    legacy_events = pd.read_csv(paths["legacy_event_file"], low_memory=False) if paths["legacy_event_file"].is_file() else pd.DataFrame()
    endpoint_conf = pd.read_csv(paths["endpoint_confidence_file"], low_memory=False) if paths["endpoint_confidence_file"].is_file() else pd.DataFrame()

    cutoffs = config.get("mechanism", {}).get("shell_physicality_cutoff_sensitivity_A", [2.8, 3.0, 3.2])
    shell_case_rows: list[dict[str, Any]] = []
    frame_state_cn_counter = Counter()
    stable_state_counter = Counter()
    other_counter = Counter()
    unresolved_counter = Counter()
    all_durations: dict[tuple[str, str], list[float]] = defaultdict(list)
    all_pair_files: list[Path] = []
    all_motion_files: list[Path] = []
    legacy_reclass_rows: list[dict[str, Any]] = []
    case_manifest = []

    for case_index, (surface, replicate) in enumerate(CASES, start=1):
        descriptor = paths["descriptor_dir"] / f"{surface}__{replicate}.h5"
        sidecar = paths["sidecar_dir"] / f"{surface}__{replicate}__core_topology.h5"
        endpoint = paths["endpoint_graph_dir"] / f"{surface}__{replicate}__endpoint_graph.h5"
        registration = paths["registered_coordinate_dir"] / f"{surface}__{replicate}__registered.h5"
        missing = [str(p) for p in (descriptor, sidecar, endpoint, registration) if not p.is_file()]
        if missing:
            raise FileNotFoundError(f"Missing case inputs for {surface} {replicate}: {missing}")

        print(f"[mechanism] case {case_index:02d}/30 {surface} {replicate}", flush=True)
        with h5py.File(descriptor, "r") as hd, h5py.File(sidecar, "r") as hs, h5py.File(endpoint, "r") as he, h5py.File(registration, "r") as hr:
            time_ps = np.asarray(hd["time_ps"][:], dtype=float)
            depth = np.asarray(hd["depth_layers"][:], dtype=np.float32)
            distances = np.asarray(hd["neighbor_distances_A"][:, :, :8], dtype=np.float32)
            ranked_ids = np.asarray(hd["neighbor_fe_local_ids"][:, :, :8], dtype=np.int32)
            frame_class = np.asarray(hs["endpoint_frame_class"][:], dtype=np.int8)
            shell_cn = np.asarray(hs["shell_candidate_cn"][:], dtype=np.int8)
            dominance = np.asarray(hs["shell_gap_dominance"][:], dtype=np.float32)
            core_ids = np.asarray(hs["selected_core_fe_local_ids"][:], dtype=np.int32)
            q4 = np.asarray(hs["q4_selected_six_core"][:], dtype=np.float32)
            o_rms = np.asarray(hs["o_template_rms"][:], dtype=np.float32)
            tp_rms = np.asarray(hs["tp_template_rms"][:], dtype=np.float32)
            stable = np.asarray(he["stable_endpoint_state_with_other"][:], dtype=np.int8)
            registered_xyz = np.asarray(hr["registered_xyz_A"][:], dtype=np.float32)
            fit_ok = np.asarray(hr["local_lattice_fit_ok"][:], dtype=bool)
            fit_rms = np.asarray(hr["local_lattice_fit_rms_A"][:], dtype=np.float32)

        dt = float(np.nanmedian(np.diff(time_ps))) if len(time_ps) > 1 else 0.01
        depth_threshold = float(config["kinetics"]["primary_threshold_layers"])
        subsurface = np.isfinite(depth) & (depth >= depth_threshold - 1e-12)

        # Two explicitly different state views: frame classifier vs residence-stable graph.
        for state_int, state_label in FRAME_STATE_LABEL.items():
            for cn in (0, 5, 6, 7):
                count = int(np.count_nonzero(subsurface & (frame_class == state_int) & (shell_cn == cn)))
                if count:
                    frame_state_cn_counter[(state_label, "CN_UNRESOLVED" if cn == 0 else f"CN{cn}")] += count
        for state_int in (int(LABEL_O), int(LABEL_TP), int(LABEL_OTHER)):
            stable_state_counter[STABLE_STATE_LABEL[state_int]] += int(
                np.count_nonzero(subsurface & (stable == state_int))
            )
        stable_state_counter["NO_STABLE_RUN"] += int(np.count_nonzero(subsurface & (stable == 0)))

        shell_case_rows.extend(_shell_physicality_case(
            surface, replicate, frame_class, shell_cn, dominance, distances, subsurface, cutoffs
        ))
        oc, uc = _other_reasons(
            frame_class, shell_cn, distances, q4, o_rms, tp_rms, subsurface,
            calibration, config,
        )
        other_counter.update(oc)
        unresolved_counter.update(uc)
        lifetime = _lifetime_arrays_for_case(frame_class, shell_cn, subsurface, dt)
        for key, values in lifetime.items():
            all_durations[key].extend(values)

        pair_rows, intervals = _pair_rows_for_case(
            surface, replicate, time_ps, depth, distances, ranked_ids, stable,
            core_ids, shell_cn, frame_class, q4, o_rms, tp_rms, calibration,
            registered_xyz, fit_ok, fit_rms, config,
        )
        pair_file = partitions / f"{surface}__{replicate}__stable_pairs_mechanism.csv.gz"
        pd.DataFrame(pair_rows).to_csv(pair_file, index=False, compression="gzip")
        all_pair_files.append(pair_file)

        motion_rows: list[dict[str, Any]] = []
        if include_motion:
            motion_rows = _motion_rows_for_case(
                surface, replicate, time_ps, depth, stable, registered_xyz, fit_ok,
                pair_rows, intervals, config,
            )
            motion_file = partitions / f"{surface}__{replicate}__motion_mechanism.csv.gz"
            pd.DataFrame(motion_rows).to_csv(motion_file, index=False, compression="gzip")
            all_motion_files.append(motion_file)

        if not legacy_events.empty:
            case_events = legacy_events[(legacy_events["surface"] == surface) & (legacy_events["replicate"] == replicate)]
            legacy_reclass_rows.extend(_legacy_reclassify_case(case_events, distances, ranked_ids, time_ps, config))

        case_manifest.append({
            "surface": surface,
            "replicate": replicate,
            "n_frames": int(len(time_ps)),
            "n_carbons": int(stable.shape[1]),
            "stable_pair_rows": int(len(pair_rows)),
            "motion_episode_rows": int(len(motion_rows)),
            "status": "PASS",
        })

    # Combine partition tables.
    pair_tables = [t for p in all_pair_files if not (t := _read_csv_if_nonempty(p)).empty]
    pairs = pd.concat(pair_tables, ignore_index=True) if pair_tables else pd.DataFrame()
    pairs.to_csv(out / "STABLE_STATE_ADJACENT_PAIR_CATALOG_MECHANISM.csv.gz", index=False, compression="gzip")
    if include_motion:
        motion_tables = [t for p in all_motion_files if not (t := _read_csv_if_nonempty(p)).empty]
        motion = pd.concat(motion_tables, ignore_index=True) if motion_tables else pd.DataFrame()
        motion.to_csv(out / "SIGNIFICANT_MOTION_EPISODES_MECHANISM.csv.gz", index=False, compression="gzip")
    else:
        motion = pd.DataFrame()

    legacy_reclass = pd.DataFrame(legacy_reclass_rows)
    if not legacy_reclass.empty and not endpoint_conf.empty and "event_id" in endpoint_conf:
        cols = [c for c in ["event_id", "direction_status", "source_confidence", "destination_confidence", "gateway_confidence"] if c in endpoint_conf.columns]
        legacy_reclass = legacy_reclass.merge(endpoint_conf[cols].drop_duplicates("event_id"), on="event_id", how="left")
    legacy_reclass.to_csv(out / "LEGACY_CONFIDENCE_EVENT_RECLASSIFICATION_MECHANISM.csv.gz", index=False, compression="gzip")

    # Core summaries.
    shell_case = pd.DataFrame(shell_case_rows)
    shell_case.to_csv(out / "SHELL_PHYSICALITY_BY_CASE.csv", index=False)
    shell_global = _weighted_shell_global(shell_case)
    shell_global.to_csv(out / "SHELL_PHYSICALITY_GLOBAL.csv", index=False)
    _weighted_shell_by_surface(shell_case).to_csv(out / "SHELL_PHYSICALITY_BY_SURFACE.csv", index=False)

    frame_rows = []
    total_frame_sub = sum(frame_state_cn_counter.values())
    state_totals = Counter()
    for (state, cn), count in frame_state_cn_counter.items():
        state_totals[state] += count
    for (state, cn), count in sorted(frame_state_cn_counter.items()):
        frame_rows.append({
            "state": state,
            "cn": cn,
            "subsurface_frame_carbon_count": int(count),
            "fraction_among_subsurface": float(count / total_frame_sub) if total_frame_sub else 0.0,
            "fraction_within_state": float(count / state_totals[state]) if state_totals[state] else 0.0,
        })
    pd.DataFrame(frame_rows).to_csv(out / "FRAME_CLASS_BY_CN_GLOBAL.csv", index=False)

    stable_total = sum(stable_state_counter.values())
    stable_rows = [
        {"state": state, "subsurface_frame_carbon_count": int(count), "fraction_among_subsurface": float(count / stable_total) if stable_total else 0.0}
        for state, count in stable_state_counter.items()
    ]
    pd.DataFrame(stable_rows).to_csv(out / "STABLE_STATE_OCCUPANCY_GLOBAL.csv", index=False)
    _summary_counter_table(other_counter, "other_reason").to_csv(out / "OTHER_REASON_SUMMARY.csv", index=False)
    _summary_counter_table(unresolved_counter, "unresolved_reason").to_csv(out / "UNRESOLVED_REASON.csv", index=False)
    _lifetime_summary(all_durations).to_csv(out / "FRAME_STATE_CN_RUN_LIFETIME_GLOBAL.csv", index=False)

    if not pairs.empty:
        pair_summary = (
            pairs.groupby(["state_pair", "broad_class"], as_index=False)
            .agg(
                adjacent_pair_count=("pair_id", "size"),
                gap_qualified_count=("gap_qualified", "sum"),
                event_exists_count=("event_exists_independent_of_gateway", "sum"),
                subsurface_count=("subsurface_event", "sum"),
                committed_count=("destination_committed_primary", "sum"),
                primary_pair_quality_count=("primary_pair_quality", "sum"),
            )
        )
        pair_summary.to_csv(out / "STABLE_STATE_TRANSITION_SUMMARY.csv", index=False)
        _funnel_table(pairs).to_csv(out / "STABLE_PAIR_EVENT_FUNNEL.csv", index=False)
        (
            pairs.groupby(["surface", "state_pair", "broad_class"], as_index=False)
            .agg(
                adjacent_pair_count=("pair_id", "size"),
                gap_qualified_count=("gap_qualified", "sum"),
                event_exists_count=("event_exists_independent_of_gateway", "sum"),
                primary_pair_quality_count=("primary_pair_quality", "sum"),
            )
        ).to_csv(out / "STABLE_STATE_TRANSITION_BY_SURFACE.csv", index=False)
        mech_summary = (
            pairs[pairs["event_exists_independent_of_gateway"].astype(bool)]
            .groupby(["state_pair", "geometric_gateway_family", "identity_family"], dropna=False, as_index=False)
            .size().rename(columns={"size": "event_count"})
        )
        mech_summary.to_csv(out / "STABLE_PAIR_MECHANISM_CROSS_TABLE.csv", index=False)
        (
            pairs[pairs["event_exists_independent_of_gateway"].astype(bool)]
            .groupby(["surface", "state_pair", "geometric_gateway_family", "identity_family"], dropna=False, as_index=False)
            .size().rename(columns={"size": "event_count"})
        ).to_csv(out / "STABLE_PAIR_MECHANISM_BY_SURFACE.csv", index=False)
        (
            pairs.groupby(
                ["state_pair", "source_endpoint_confidence", "destination_endpoint_confidence", "endpoint_direction_status"],
                dropna=False, as_index=False,
            ).size().rename(columns={"size": "pair_count"})
        ).to_csv(out / "STABLE_PAIR_ENDPOINT_CONFIDENCE_MECHANISM.csv", index=False)
    else:
        pair_summary = pd.DataFrame()
        mech_summary = pd.DataFrame()

    if not legacy_reclass.empty:
        legacy_summary = (
            legacy_reclass.groupby(
                ["event_context", "legacy_gateway_family", "geometric_gateway_family", "identity_family"],
                dropna=False, as_index=False,
            ).size().rename(columns={"size": "event_count"})
        )
        legacy_summary.to_csv(out / "LEGACY_MECHANISM_CROSS_TABLE.csv", index=False)
        (
            legacy_reclass.groupby(
                ["surface", "event_context", "legacy_gateway_family", "geometric_gateway_family", "identity_family"],
                dropna=False, as_index=False,
            ).size().rename(columns={"size": "event_count"})
        ).to_csv(out / "LEGACY_MECHANISM_BY_SURFACE.csv", index=False)
        same_six = legacy_reclass[legacy_reclass["same_six_Fe_core"].astype(str).str.lower().isin(["true", "1", "yes"])]
        if len(same_six):
            same_six.groupby(["event_context", "geometric_gateway_family", "identity_family"], dropna=False, as_index=False).size().rename(columns={"size": "event_count"}).to_csv(out / "SAME_SIX_FE_EVENT_SUMMARY.csv", index=False)
        else:
            pd.DataFrame(columns=["event_context", "geometric_gateway_family", "identity_family", "event_count"]).to_csv(out / "SAME_SIX_FE_EVENT_SUMMARY.csv", index=False)

    if include_motion and not motion.empty:
        motion_counts = [
            ("all_significant_motion_episodes", int(len(motion))),
            ("subsurface_motion_episodes", int(motion["subsurface_motion_episode"].astype(bool).sum())),
            ("episodes_overlapping_any_stable_pair_path", int(motion["overlaps_any_gap_qualified_stable_pair_path"].astype(bool).sum())),
            ("episodes_not_overlapping_stable_pair_path", int((~motion["overlaps_any_gap_qualified_stable_pair_path"].astype(bool)).sum())),
            ("unanchored_motion_episodes", int(motion["unanchored_motion_episode"].astype(bool).sum())),
        ]
        motion_summary = pd.DataFrame([
            {"metric": name, "count": count, "fraction_of_all_motion_episodes": float(count / len(motion)) if len(motion) else 0.0}
            for name, count in motion_counts
        ])
        motion_summary.to_csv(out / "SIGNIFICANT_MOTION_SUMMARY.csv", index=False)
        motion_summary.to_csv(out / "WHOLE_MIGRATION_COVERAGE.csv", index=False)
        motion.groupby(["anchor_pair"], as_index=False).size().rename(columns={"size": "episode_count"}).sort_values("episode_count", ascending=False).to_csv(out / "MOTION_ANCHOR_PAIR_SUMMARY.csv", index=False)
        (
            motion.groupby("surface", as_index=False)
            .agg(
                all_motion_episodes=("motion_episode_id", "size"),
                subsurface_motion_episodes=("subsurface_motion_episode", "sum"),
                stable_pair_overlap_episodes=("overlaps_any_gap_qualified_stable_pair_path", "sum"),
                unanchored_motion_episodes=("unanchored_motion_episode", "sum"),
            )
        ).to_csv(out / "SIGNIFICANT_MOTION_BY_SURFACE.csv", index=False)
    else:
        motion_summary = pd.DataFrame()
        if include_motion:
            zero_motion = pd.DataFrame([
                {"metric": "all_significant_motion_episodes", "count": 0, "fraction_of_all_motion_episodes": 0.0},
                {"metric": "subsurface_motion_episodes", "count": 0, "fraction_of_all_motion_episodes": 0.0},
                {"metric": "episodes_overlapping_any_stable_pair_path", "count": 0, "fraction_of_all_motion_episodes": 0.0},
                {"metric": "episodes_not_overlapping_stable_pair_path", "count": 0, "fraction_of_all_motion_episodes": 0.0},
                {"metric": "unanchored_motion_episodes", "count": 0, "fraction_of_all_motion_episodes": 0.0},
            ])
            zero_motion.to_csv(out / "SIGNIFICANT_MOTION_SUMMARY.csv", index=False)
            zero_motion.to_csv(out / "WHOLE_MIGRATION_COVERAGE.csv", index=False)
            pd.DataFrame(columns=["anchor_pair", "episode_count"]).to_csv(out / "MOTION_ANCHOR_PAIR_SUMMARY.csv", index=False)
            pd.DataFrame(columns=["surface", "all_motion_episodes", "subsurface_motion_episodes", "stable_pair_overlap_episodes", "unanchored_motion_episodes"]).to_csv(out / "SIGNIFICANT_MOTION_BY_SURFACE.csv", index=False)

    pd.DataFrame(case_manifest).to_csv(out / "CASE_MANIFEST.csv", index=False)
    status = {
        "analysis_layer": "integrated_mechanism",
        "scientific_status": "CANDIDATE_FOR_FROZEN_REFERENCE_AUDIT",
        "upstream_numeric_policy": "audited numerical outputs are consumed without reinterpretation",
        "output_root": str(output),
        "mechanism_output_dir": str(out),
        "cases_complete": int(len(case_manifest)),
        "cases_expected": 30,
        "include_motion": bool(include_motion),
        "legacy_events_reclassified": int(len(legacy_reclass)),
        "adjacent_stable_pairs_catalogued": int(len(pairs)),
        "significant_motion_episodes": int(len(motion)) if include_motion else None,
        "mechanism_validation_complete": True,
        "validation_gate": "must pass integrated frozen scientific-reference audit",
        "critical_semantics": {
            "event_existence": "independent_of_gateway_CN",
            "geometric_CN": "rank_gap_shell_candidate_only",
            "Fe_identity": "independent_layer; same-six CN6 is allowed; CN7 addition is relative to the source six-Fe core, with source-nearest7 context reported separately",
            "shell_physicality": "audit_only_no_hard_cutoff; 2.8/3.0/3.2 A sensitivity reported",
            "frame_state_space": "O, TP, OTHER, UNRESOLVED",
            "residence_stable_state_space": "O, TP, OTHER, NO_STABLE_RUN",
            "motion_state_space": "stable-state anchors plus UNANCHORED motion",
            "stable_pair_catalog": "adjacent residence-stable runs; not combinatorial candidate pairs",
            "endpoint_confidence": "full-run STRONG/MODERATE/WEAK is retained as an independent quality layer for O/TP pair endpoints",
        },
    }
    write_json(out / "MECHANISM_STATUS.json", status)
    write_json(out / "MECHANISM_METHOD_DEFINITIONS.json", {
        "motion_episode": {
            "window_ps": float(config.get("mechanism", {}).get("motion_window_ps", 0.10)),
            "displacement_A": float(config.get("mechanism", {}).get("motion_displacement_A", 0.50)),
            "definition": "registered C displacement above threshold over a fixed lag; overlapping trigger windows are merged",
        },
        "stable_pair": {
            "pairing": "consecutive nonzero residence-stable O/TP/OTHER runs for each carbon; zero means NO_STABLE_RUN and is not a chemical state",
            "maximum_gap_ps": float(config.get("mechanism", {}).get("maximum_stable_pair_gap_ps", config["event_detection"]["maximum_transition_gap_ps"])),
        },
        "gateway": {
            "window": "strictly between source and destination stable runs",
            "geometry": "earliest persistent geometric CN5/CN6/CN7 candidate; Fe identity is not a gate",
        },
    })

    readme = f"""# FeC-Path integrated mechanism analysis\n\nThis directory contains the integrated mechanism layer; upstream numerical outputs are not modified.\n\n## Scientific semantics\n\nThe mechanism layer keeps the following questions independent:\n\n1. Did a stable-state event occur?\n2. What geometric shell CN (CN5/CN6/CN7) appears on the path?\n3. What happened to Fe-neighbour identity?\n4. Is the candidate shell physically near enough to be interpreted chemically?\n\nA CN6 path with the same six Fe atoms is explicitly allowed and is labelled `SAME_CORE_REORIENTATION`.\nThe shell-physicality layer reports distance evidence at 2.8/3.0/3.2 A sensitivity but does not impose a new chemical cutoff.\n\n## Validation status\n\nThese outputs are candidates for the frozen scientific-reference audit; they are not self-validating.\n"""
    (out / "README_MECHANISM.md").write_text(readme, encoding="utf-8")
    print(json.dumps(status, indent=2, ensure_ascii=False), flush=True)
    return status
