#!/usr/bin/env python3
from __future__ import annotations

import argparse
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

from ..core.baseline import load_config
from ..core.topology import (
    LABEL_O, LABEL_TP, LABEL_OTHER, LABEL_UNRESOLVED, spectrum_rms
)
from ..core.common import CASES


FRAME_LABEL = {
    int(LABEL_O): "O",
    int(LABEL_TP): "TP",
    int(LABEL_OTHER): "OTHER",
    int(LABEL_UNRESOLVED): "UNRESOLVED",
}
STABLE_LABEL = {
    int(LABEL_O): "O",
    int(LABEL_TP): "TP",
    int(LABEL_OTHER): "OTHER",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write_json(path: Path, data: Any) -> None:
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def bool_value(v: Any) -> bool:
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    return str(v).strip().lower() in {"true", "1", "yes", "y"}


def fnum(v: Any, default: float = np.nan) -> float:
    try:
        return float(v)
    except Exception:
        return default


def mode_value(values: Iterable[str], default: str = "NONE") -> tuple[str, float]:
    vals = [str(v) for v in values if str(v) not in {"", "nan", "None"}]
    if not vals:
        return default, 0.0
    value, count = Counter(vals).most_common(1)[0]
    return value, count / len(vals)


def resolve_inputs(output: Path) -> dict[str, Path]:
    manifest = json.loads((output / "RUN_MANIFEST.json").read_text(encoding="utf-8"))
    inputs = manifest.get("inputs", {})
    defaults = {
        "descriptor_dir": output / "01_fresh_descriptors",
        "sidecar_dir": output / "04_endpoint_core" / "sidecars",
        "endpoint_graph_dir": output / "05_direct_endpoint_graph",
    }

    def resolve(name: str) -> Path:
        candidates: list[Path] = []
        raw = inputs.get(name)
        if raw:
            p = Path(raw)
            candidates.append(p)
            if not p.is_absolute():
                candidates.append(output / p)
        candidates.append(defaults[name])
        for p in candidates:
            if p.is_dir():
                return p.resolve()
        raise FileNotFoundError(f"Required input directory {name} not found. Checked: {candidates}")

    return {k: resolve(k) for k in defaults}


def other_reason_labels(
    frame_class: np.ndarray,
    q4: np.ndarray,
    o_rms: np.ndarray,
    tp_rms: np.ndarray,
    calibration: dict[str, Any],
) -> np.ndarray:
    cls = np.asarray(frame_class)
    qv = np.asarray(q4, dtype=float)
    orms = np.asarray(o_rms, dtype=float)
    trms = np.asarray(tp_rms, dtype=float)

    tp_q = float(calibration["q4_tp_candidate_max"])
    o_q = float(calibration["q4_o_candidate_min"])
    o_lim = float(calibration["o_template_rms_max"])
    tp_lim = float(calibration["tp_template_rms_max"])
    margin = float(calibration["minimum_template_margin"])

    reason = np.full(cls.shape, "NOT_OTHER", dtype=object)
    other = cls == int(LABEL_OTHER)

    nonfinite_q = other & ~np.isfinite(qv)
    reason[nonfinite_q] = "Q4_NONFINITE"

    finite = other & np.isfinite(qv)
    intermediate = finite & (qv > tp_q) & (qv < o_q)
    reason[intermediate] = "Q4_INTERMEDIATE_BAND"

    tp_like = finite & (qv <= tp_q)
    tp_rms_fail = ~np.isfinite(trms) | (trms > tp_lim + 1e-12)
    tp_margin_fail = ~np.isfinite(orms) | ~np.isfinite(trms) | (trms + margin > orms + 1e-12)
    reason[tp_like & tp_rms_fail & tp_margin_fail] = "TP_LIKE_Q4__RMS_AND_MARGIN_FAIL"
    reason[tp_like & tp_rms_fail & ~tp_margin_fail] = "TP_LIKE_Q4__TP_TEMPLATE_RMS_FAIL"
    reason[tp_like & ~tp_rms_fail & tp_margin_fail] = "TP_LIKE_Q4__TEMPLATE_MARGIN_FAIL"
    reason[tp_like & ~tp_rms_fail & ~tp_margin_fail] = "TP_LIKE_Q4__OTHER_CORE_FAILURE"

    o_like = finite & (qv >= o_q)
    o_rms_fail = ~np.isfinite(orms) | (orms > o_lim + 1e-12)
    o_margin_fail = ~np.isfinite(orms) | ~np.isfinite(trms) | (orms + margin > trms + 1e-12)
    reason[o_like & o_rms_fail & o_margin_fail] = "O_LIKE_Q4__RMS_AND_MARGIN_FAIL"
    reason[o_like & o_rms_fail & ~o_margin_fail] = "O_LIKE_Q4__O_TEMPLATE_RMS_FAIL"
    reason[o_like & ~o_rms_fail & o_margin_fail] = "O_LIKE_Q4__TEMPLATE_MARGIN_FAIL"
    reason[o_like & ~o_rms_fail & ~o_margin_fail] = "O_LIKE_Q4__OTHER_CORE_FAILURE"

    reason[other & (reason == "NOT_OTHER")] = "OTHER_REASON_UNASSIGNED"
    return reason


def shape_map_coordinate(
    o_rms: np.ndarray,
    tp_rms: np.ndarray,
    template_separation_rms: float,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Project a point in the frozen 15D pairwise-cosine descriptor space
    onto the straight line joining the calibrated O and TP template spectra.

    lambda_OTP = 0 at the O template and 1 at the TP template.
    h_OTP is the RMS perpendicular distance from that O--TP template line.

    This is a project-specific continuous shape-map diagnostic, NOT a SHAPE/CShM
    value and NOT a Bailar twist angle.
    """
    d_o = np.asarray(o_rms, dtype=float)
    d_tp = np.asarray(tp_rms, dtype=float)
    D = float(template_separation_rms)
    if not np.isfinite(D) or D <= 1e-12:
        raise ValueError(f"Invalid O--TP template separation: {D}")
    lam = (d_o * d_o + D * D - d_tp * d_tp) / (2.0 * D * D)
    h2 = d_o * d_o - (lam * D) ** 2
    # Small negative values can arise from float rounding.
    h = np.sqrt(np.maximum(h2, 0.0))
    invalid = ~np.isfinite(d_o) | ~np.isfinite(d_tp)
    lam[invalid] = np.nan
    h[invalid] = np.nan
    return lam, h


def contiguous_nonzero_runs(stable_1d: np.ndarray) -> list[dict[str, int]]:
    a = np.asarray(stable_1d, dtype=np.int8)
    runs: list[dict[str, int]] = []
    i = 0
    while i < len(a):
        if int(a[i]) == 0:
            i += 1
            continue
        state = int(a[i])
        j = i + 1
        while j < len(a) and int(a[j]) == state:
            j += 1
        runs.append({"state": state, "start": i, "end": j - 1})
        i = j
    return runs


def bridge_thresholds(config: dict[str, Any]) -> list[tuple[str, float | None]]:
    source = float(config["endpoint_core"]["maximum_hysteresis_gap_ps"])
    raw = [
        ("SOURCE_HYSTERESIS", source),
        ("BRIDGE_0P05_PS", 0.05),
        ("BRIDGE_0P10_PS", 0.10),
        ("BRIDGE_0P20_PS", 0.20),
        ("BRIDGE_0P50_PS", 0.50),
        ("NO_STABLE_STATE_UNLIMITED", None),
    ]
    out = []
    seen = set()
    for name, value in raw:
        key = None if value is None else round(float(value), 12)
        if key in seen:
            continue
        seen.add(key)
        out.append((name, value))
    return out


def build_other_macroepisodes_for_carbon(
    stable_1d: np.ndarray,
    dt_ps: float,
    bridge_ps: float | None,
) -> list[dict[str, Any]]:
    """
    Merge consecutive residence-stable OTHER runs only when the interval between
    them contains NO residence-stable O/TP state. A finite bridge policy also
    requires the zero-state gap to be <= bridge_ps.

    This never bridges through an accepted stable O or TP run.
    """
    runs = contiguous_nonzero_runs(stable_1d)
    result: list[dict[str, Any]] = []
    i = 0
    while i < len(runs):
        if runs[i]["state"] != int(LABEL_OTHER):
            i += 1
            continue

        first_idx = i
        last_idx = i
        start = runs[i]["start"]
        end = runs[i]["end"]
        gaps: list[int] = []

        j = i + 1
        while j < len(runs) and runs[j]["state"] == int(LABEL_OTHER):
            gap_frames = runs[j]["start"] - end - 1
            gap_ps = gap_frames * dt_ps
            allowed = bridge_ps is None or gap_ps <= float(bridge_ps) + 1e-12
            if not allowed:
                break
            gaps.append(gap_frames)
            last_idx = j
            end = runs[j]["end"]
            j += 1

        prev_state = runs[first_idx - 1]["state"] if first_idx > 0 else 0
        next_state = runs[last_idx + 1]["state"] if last_idx + 1 < len(runs) else 0

        result.append({
            "start": start,
            "end": end,
            "first_run_index": first_idx,
            "last_run_index": last_idx,
            "n_stable_other_runs": last_idx - first_idx + 1,
            "n_bridged_gaps": len(gaps),
            "bridged_gap_frames_total": int(sum(gaps)),
            "bridged_gap_frames_max": int(max(gaps)) if gaps else 0,
            "previous_stable_state": int(prev_state),
            "next_stable_state": int(next_state),
        })
        i = last_idx + 1
    return result


def exact_case_group_summary(
    rows: list[dict[str, Any]],
    surface: str,
    replicate: str,
    group_type: str,
    group_name: str,
    lam: np.ndarray,
    h: np.ndarray,
) -> None:
    mask = np.isfinite(lam) & np.isfinite(h)
    x = np.asarray(lam[mask], dtype=float)
    y = np.asarray(h[mask], dtype=float)
    if len(x) == 0:
        rows.append({
            "surface": surface, "replicate": replicate,
            "group_type": group_type, "group_name": group_name,
            "count": 0,
            "lambda_mean": np.nan, "lambda_median": np.nan,
            "lambda_p10": np.nan, "lambda_p90": np.nan,
            "offpath_rms_mean": np.nan, "offpath_rms_median": np.nan,
            "offpath_rms_p90": np.nan,
            "lambda_between_0_and_1_fraction": np.nan,
        })
        return
    rows.append({
        "surface": surface, "replicate": replicate,
        "group_type": group_type, "group_name": group_name,
        "count": int(len(x)),
        "lambda_mean": float(np.mean(x)),
        "lambda_median": float(np.median(x)),
        "lambda_p10": float(np.quantile(x, 0.10)),
        "lambda_p90": float(np.quantile(x, 0.90)),
        "offpath_rms_mean": float(np.mean(y)),
        "offpath_rms_median": float(np.median(y)),
        "offpath_rms_p90": float(np.quantile(y, 0.90)),
        "lambda_between_0_and_1_fraction": float(np.mean((x >= 0.0) & (x <= 1.0))),
    })


def overlap_any(intervals: list[tuple[int, int]], start: int, end: int) -> bool:
    # Lists here are small per carbon; simple loop is safer and sufficient.
    for a, b in intervals:
        if a > end:
            return False
        if b >= start and a <= end:
            return True
    return False


def main() -> int:
    ap = argparse.ArgumentParser(
        description="FeC-Path O-TP shape-map audit + non-O/TP macroepisode analysis."
    )
    ap.add_argument("--output", required=True)
    ap.add_argument("--package", required=True)
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()

    output = Path(args.output).expanduser().resolve()
    package = Path(args.package).expanduser().resolve()
    outdir = Path(args.outdir).expanduser().resolve() if args.outdir else output / "shape_macroepisodes"

    if not output.is_dir():
        raise FileNotFoundError(output)
    if not package.is_dir():
        raise FileNotFoundError(package)

    mechanism = output / "mechanism"
    non_otp = output / "non_otp_structure"
    event_context = output / "event_context"
    for p in [mechanism, event_context]:
        if not p.is_dir():
            raise FileNotFoundError(f"Missing required upstream directory: {p}")

    if outdir.exists():
        if args.overwrite:
            shutil.rmtree(outdir)
        elif any(outdir.iterdir()):
            raise FileExistsError(f"{outdir} already exists; use --overwrite if intentional")
    outdir.mkdir(parents=True, exist_ok=True)

    config = load_config(package)
    run_manifest = json.loads((output / "RUN_MANIFEST.json").read_text(encoding="utf-8"))
    calibration = run_manifest.get("calibration")
    if not isinstance(calibration, dict):
        raise KeyError("RUN_MANIFEST.json missing calibration")

    o_template = np.asarray(calibration["o_template_spectrum"], dtype=float)
    tp_template = np.asarray(calibration["tp_template_spectrum"], dtype=float)
    D = float(spectrum_rms(o_template[None, :], tp_template[None, :])[0])
    if not np.isfinite(D) or D <= 1e-12:
        raise ValueError("O and TP calibrated templates are not separable")

    # Exact endpoint self-check in the frozen descriptor space.
    lam_test, h_test = shape_map_coordinate(
        np.asarray([0.0, D]),
        np.asarray([D, 0.0]),
        D,
    )
    if not (abs(lam_test[0]) < 1e-10 and abs(lam_test[1] - 1.0) < 1e-10):
        raise AssertionError("Shape-map endpoint lambda self-test failed")
    if not np.all(h_test < 1e-10):
        raise AssertionError("Shape-map endpoint off-path self-test failed")

    paths = resolve_inputs(output)
    depth_threshold = float(config["kinetics"]["primary_threshold_layers"])
    bridge_policies = bridge_thresholds(config)

    event_context_status_path = event_context / "EVENT_CONTEXT_STATUS.json"
    event_context_status = json.loads(event_context_status_path.read_text(encoding="utf-8"))
    mechanism_status_path = mechanism / "MECHANISM_STATUS.json"
    mechanism_status = json.loads(mechanism_status_path.read_text(encoding="utf-8")) if mechanism_status_path.is_file() else {}

    shape_rows: list[dict[str, Any]] = []
    macro_complete_rows: list[dict[str, Any]] = []
    macro_summary_counter: dict[tuple, Counter] = defaultdict(Counter)
    motion_summary_counter: dict[tuple, Counter] = defaultdict(Counter)
    case_integrity: list[dict[str, Any]] = []

    total_motion = 0
    total_subsurface_motion = 0
    total_uncovered_subsurface_motion = 0
    total_stable_pairs = 0
    total_other_frames = 0
    total_unassigned_other = 0

    for case_idx, (surface, replicate) in enumerate(CASES, start=1):
        print(f"[SHAPE/MACRO] case {case_idx:02d}/30 {surface} {replicate}", flush=True)

        descriptor = paths["descriptor_dir"] / f"{surface}__{replicate}.h5"
        sidecar = paths["sidecar_dir"] / f"{surface}__{replicate}__core_topology.h5"
        endpoint = paths["endpoint_graph_dir"] / f"{surface}__{replicate}__endpoint_graph.h5"
        pair_file = mechanism / "partitions" / f"{surface}__{replicate}__stable_pairs_mechanism.csv.gz"
        motion_file = mechanism / "partitions" / f"{surface}__{replicate}__motion_mechanism.csv.gz"
        missing = [str(p) for p in [descriptor, sidecar, endpoint, pair_file, motion_file] if not p.is_file()]
        if missing:
            raise FileNotFoundError(f"Missing inputs for {surface} {replicate}: {missing}")

        with h5py.File(descriptor, "r") as hd, h5py.File(sidecar, "r") as hs, h5py.File(endpoint, "r") as he:
            time_ps = np.asarray(hd["time_ps"][:], dtype=float)
            depth = np.asarray(hd["depth_layers"][:], dtype=np.float32)
            frame_class = np.asarray(hs["endpoint_frame_class"][:], dtype=np.int8)
            shell_cn = np.asarray(hs["shell_candidate_cn"][:], dtype=np.int8)
            q4 = np.asarray(hs["q4_selected_six_core"][:], dtype=np.float32)
            o_rms = np.asarray(hs["o_template_rms"][:], dtype=np.float32)
            tp_rms = np.asarray(hs["tp_template_rms"][:], dtype=np.float32)
            stable = np.asarray(he["stable_endpoint_state_with_other"][:], dtype=np.int8)

        if not (depth.shape == frame_class.shape == shell_cn.shape == q4.shape == o_rms.shape == tp_rms.shape == stable.shape):
            raise ValueError(f"Shape mismatch in {surface} {replicate}")

        dt = float(np.nanmedian(np.diff(time_ps))) if len(time_ps) > 1 else 0.01
        subsurface = np.isfinite(depth) & (depth >= depth_threshold - 1e-12)
        reason = other_reason_labels(frame_class, q4, o_rms, tp_rms, calibration)
        lam, offpath = shape_map_coordinate(o_rms, tp_rms, D)

        other_sub = subsurface & (frame_class == int(LABEL_OTHER))
        case_other = int(np.count_nonzero(other_sub))
        case_unassigned = int(np.count_nonzero(other_sub & (reason == "OTHER_REASON_UNASSIGNED")))
        total_other_frames += case_other
        total_unassigned_other += case_unassigned

        # SHAPE_MAP: exact per-case shape-map summaries.
        for state_value, state_name in [
            (int(LABEL_O), "O"),
            (int(LABEL_TP), "TP"),
            (int(LABEL_OTHER), "OTHER"),
            (int(LABEL_UNRESOLVED), "UNRESOLVED"),
        ]:
            m = subsurface & (frame_class == state_value)
            exact_case_group_summary(
                shape_rows, surface, replicate, "FRAME_STATE", state_name, lam[m], offpath[m]
            )

        if np.any(other_sub):
            for label in np.unique(reason[other_sub]):
                m = other_sub & (reason == label)
                exact_case_group_summary(
                    shape_rows, surface, replicate, "OTHER_REASON", str(label), lam[m], offpath[m]
                )
            for cn in [5, 6, 7, 0]:
                name = f"CN{cn}" if cn in (5, 6, 7) else "CN_UNRESOLVED"
                m = other_sub & (shell_cn == cn)
                if np.any(m):
                    exact_case_group_summary(
                        shape_rows, surface, replicate, "OTHER_SHELL", name, lam[m], offpath[m]
                    )

        pairs = pd.read_csv(pair_file, low_memory=False)
        motions = pd.read_csv(motion_file, low_memory=False)
        total_stable_pairs += len(pairs)
        total_motion += len(motions)

        # Motion rows by carbon for later macroepisode overlap checks.
        motion_by_carbon: dict[int, list[dict[str, Any]]] = defaultdict(list)
        for _, mr in motions.iterrows():
            c = int(mr["carbon_local_index"])
            is_sub = bool_value(mr.get("subsurface_motion_episode", False))
            uncovered = not bool_value(mr.get("overlaps_any_gap_qualified_stable_pair_path", False))
            if is_sub:
                total_subsurface_motion += 1
                total_uncovered_subsurface_motion += int(uncovered)
            motion_by_carbon[c].append({
                "start": int(mr["start_frame"]),
                "end": int(mr["end_frame"]),
                "subsurface": is_sub,
                "uncovered": uncovered,
            })
        for c in motion_by_carbon:
            motion_by_carbon[c].sort(key=lambda x: (x["start"], x["end"]))

        # Build macroepisodes separately for every sensitivity policy.
        policy_intervals_by_carbon: dict[str, dict[int, list[tuple[int, int]]]] = {
            name: defaultdict(list) for name, _ in bridge_policies
        }
        policy_anchored_intervals_by_carbon: dict[str, dict[int, list[tuple[int, int]]]] = {
            name: defaultdict(list) for name, _ in bridge_policies
        }

        for carbon in range(stable.shape[1]):
            for policy_name, bridge_ps in bridge_policies:
                macros = build_other_macroepisodes_for_carbon(stable[:, carbon], dt, bridge_ps)
                for macro in macros:
                    start = int(macro["start"])
                    end = int(macro["end"])
                    prev_state = int(macro["previous_stable_state"])
                    next_state = int(macro["next_stable_state"])
                    prev_name = STABLE_LABEL.get(prev_state, "BOUNDARY")
                    next_name = STABLE_LABEL.get(next_state, "BOUNDARY")
                    seq = f"{prev_name}_TO_OTHERSTAR_TO_{next_name}"

                    policy_intervals_by_carbon[policy_name][carbon].append((start, end))
                    is_ot_anchored = prev_state in (int(LABEL_O), int(LABEL_TP)) and next_state in (int(LABEL_O), int(LABEL_TP))
                    if is_ot_anchored:
                        policy_anchored_intervals_by_carbon[policy_name][carbon].append((start, end))

                    key = (surface, replicate, policy_name, seq)
                    macro_summary_counter[key]["macroepisode_count"] += 1
                    macro_summary_counter[key]["stable_other_runs_absorbed"] += int(macro["n_stable_other_runs"])
                    macro_summary_counter[key]["bridged_gaps"] += int(macro["n_bridged_gaps"])

                    if not is_ot_anchored:
                        continue

                    sl = slice(start, end + 1)
                    other_mask = frame_class[sl, carbon] == int(LABEL_OTHER)
                    if not np.any(other_mask):
                        continue

                    local_reason = reason[sl, carbon][other_mask]
                    dominant_reason, reason_fraction = mode_value(local_reason.tolist(), "NO_FRAME_OTHER")
                    local_cn = shell_cn[sl, carbon][other_mask]
                    local_lam = lam[sl, carbon][other_mask]
                    local_h = offpath[sl, carbon][other_mask]

                    resolved67 = np.isin(local_cn, [6, 7])
                    resolved_cn = local_cn[resolved67]
                    first_cn = int(resolved_cn[0]) if len(resolved_cn) else 0
                    last_cn = int(resolved_cn[-1]) if len(resolved_cn) else 0
                    pos6 = np.flatnonzero(local_cn == 6)
                    pos7 = np.flatnonzero(local_cn == 7)
                    has67 = len(pos6) > 0 and len(pos7) > 0

                    n_other = int(np.count_nonzero(other_mask))
                    third = max(1, int(math.ceil(n_other / 3.0)))
                    first_idx = np.arange(0, min(third, n_other))
                    last_idx = np.arange(max(0, n_other - third), n_other)

                    def nanmedian_idx(a: np.ndarray, idx: np.ndarray) -> float:
                        x = np.asarray(a, dtype=float)[idx]
                        x = x[np.isfinite(x)]
                        return float(np.median(x)) if len(x) else np.nan

                    def cn7_frac_idx(a: np.ndarray, idx: np.ndarray) -> float:
                        x = np.asarray(a)[idx]
                        return float(np.mean(x == 7)) if len(x) else np.nan

                    lam_first = nanmedian_idx(local_lam, first_idx)
                    lam_last = nanmedian_idx(local_lam, last_idx)
                    cn7_first = cn7_frac_idx(local_cn, first_idx)
                    cn7_last = cn7_frac_idx(local_cn, last_idx)

                    if prev_state == int(LABEL_O) and next_state == int(LABEL_TP):
                        tp_minus_o_lam = lam_last - lam_first
                        tp_minus_o_cn7 = cn7_last - cn7_first
                        direction_consistent_order = bool(has67 and pos6[0] < pos7[0])
                    elif prev_state == int(LABEL_TP) and next_state == int(LABEL_O):
                        tp_minus_o_lam = lam_first - lam_last
                        tp_minus_o_cn7 = cn7_first - cn7_last
                        direction_consistent_order = bool(has67 and pos7[0] < pos6[0])
                    else:
                        tp_minus_o_lam = np.nan
                        tp_minus_o_cn7 = np.nan
                        direction_consistent_order = False

                    motion_list = motion_by_carbon.get(carbon, [])
                    overlaps_sub_motion = any(
                        m["subsurface"] and not (m["end"] < start or m["start"] > end)
                        for m in motion_list
                    )
                    overlaps_uncovered_sub_motion = any(
                        m["subsurface"] and m["uncovered"] and not (m["end"] < start or m["start"] > end)
                        for m in motion_list
                    )

                    macro_complete_rows.append({
                        "surface": surface,
                        "replicate": replicate,
                        "policy": policy_name,
                        "bridge_ps": "UNLIMITED" if bridge_ps is None else float(bridge_ps),
                        "carbon_local_index": carbon,
                        "start_frame": start,
                        "end_frame": end,
                        "duration_ps": float((end - start + 1) * dt),
                        "n_stable_other_runs": int(macro["n_stable_other_runs"]),
                        "n_bridged_gaps": int(macro["n_bridged_gaps"]),
                        "bridged_gap_ps_total": float(macro["bridged_gap_frames_total"] * dt),
                        "bridged_gap_ps_max": float(macro["bridged_gap_frames_max"] * dt),
                        "previous_stable_state": prev_name,
                        "next_stable_state": next_name,
                        "sequence_label": seq,
                        "dominant_other_reason": dominant_reason,
                        "dominant_other_reason_fraction": reason_fraction,
                        "other_frame_count": n_other,
                        "other_cn6_fraction": float(np.mean(local_cn == 6)),
                        "other_cn7_fraction": float(np.mean(local_cn == 7)),
                        "lambda_otp_median": float(np.nanmedian(local_lam)) if np.any(np.isfinite(local_lam)) else np.nan,
                        "offpath_rms_median": float(np.nanmedian(local_h)) if np.any(np.isfinite(local_h)) else np.nan,
                        "lambda_first_third_median": lam_first,
                        "lambda_last_third_median": lam_last,
                        "cn7_first_third_fraction": cn7_first,
                        "cn7_last_third_fraction": cn7_last,
                        "tp_side_minus_o_side_lambda": tp_minus_o_lam,
                        "tp_side_minus_o_side_cn7_fraction": tp_minus_o_cn7,
                        "first_resolved_shell_cn": first_cn,
                        "last_resolved_shell_cn": last_cn,
                        "has_cn6_and_cn7": bool(has67),
                        "direction_consistent_cn6_cn7_order": direction_consistent_order,
                        "overlaps_subsurface_motion": overlaps_sub_motion,
                        "overlaps_uncovered_subsurface_motion": overlaps_uncovered_sub_motion,
                    })

        # MACROEPISODE motion accounting by macroepisode sensitivity.
        for policy_name, _ in bridge_policies:
            all_map = policy_intervals_by_carbon[policy_name]
            anchor_map = policy_anchored_intervals_by_carbon[policy_name]
            for carbon, rows in motion_by_carbon.items():
                all_intervals = sorted(all_map.get(carbon, []))
                anchored_intervals = sorted(anchor_map.get(carbon, []))
                for m in rows:
                    if not m["subsurface"]:
                        continue
                    ov_all = overlap_any(all_intervals, m["start"], m["end"])
                    ov_anchor = overlap_any(anchored_intervals, m["start"], m["end"])
                    key = (surface, replicate, policy_name, "UNCOVERED" if m["uncovered"] else "COVERED")
                    motion_summary_counter[key]["motion_count"] += 1
                    motion_summary_counter[key]["overlaps_any_other_macroepisode"] += int(ov_all)
                    motion_summary_counter[key]["overlaps_ot_anchored_other_macroepisode"] += int(ov_anchor)

        case_integrity.append({
            "surface": surface,
            "replicate": replicate,
            "stable_pair_rows": int(len(pairs)),
            "motion_rows": int(len(motions)),
            "subsurface_OTHER_frames": case_other,
            "unassigned_OTHER_reason_frames": case_unassigned,
            "status": "PASS",
        })

    shape_df = pd.DataFrame(shape_rows)
    shape_df.to_csv(outdir / "SHAPE_MAP_SUMMARY_BY_CASE.csv", index=False)

    # Surface/global summaries from exact case rows. Means here are count-weighted;
    # quantile columns are summaries of case quantiles and are labeled accordingly.
    agg_rows = []
    if not shape_df.empty:
        for (gtype, gname), g in shape_df.groupby(["group_type", "group_name"], dropna=False):
            counts = np.asarray(g["count"], dtype=float)
            total = float(np.sum(counts))
            valid = counts > 0
            w = counts[valid]
            def wmean(col: str) -> float:
                vals = np.asarray(g.loc[valid, col], dtype=float)
                good = np.isfinite(vals)
                return float(np.average(vals[good], weights=w[good])) if np.any(good) else np.nan
            agg_rows.append({
                "scope": "GLOBAL",
                "group_type": gtype,
                "group_name": gname,
                "count": int(total),
                "lambda_count_weighted_case_mean": wmean("lambda_mean"),
                "offpath_count_weighted_case_mean": wmean("offpath_rms_mean"),
                "case_median_of_lambda_medians": float(np.nanmedian(g["lambda_median"])),
                "case_median_of_offpath_medians": float(np.nanmedian(g["offpath_rms_median"])),
                "case_min_lambda_median": float(np.nanmin(g["lambda_median"])) if np.any(np.isfinite(g["lambda_median"])) else np.nan,
                "case_max_lambda_median": float(np.nanmax(g["lambda_median"])) if np.any(np.isfinite(g["lambda_median"])) else np.nan,
            })
        for (surface, gtype, gname), g in shape_df.groupby(["surface", "group_type", "group_name"], dropna=False):
            counts = np.asarray(g["count"], dtype=float)
            total = float(np.sum(counts))
            valid = counts > 0
            w = counts[valid]
            def wmean_s(col: str) -> float:
                vals = np.asarray(g.loc[valid, col], dtype=float)
                good = np.isfinite(vals)
                return float(np.average(vals[good], weights=w[good])) if np.any(good) else np.nan
            agg_rows.append({
                "scope": surface,
                "group_type": gtype,
                "group_name": gname,
                "count": int(total),
                "lambda_count_weighted_case_mean": wmean_s("lambda_mean"),
                "offpath_count_weighted_case_mean": wmean_s("offpath_rms_mean"),
                "case_median_of_lambda_medians": float(np.nanmedian(g["lambda_median"])),
                "case_median_of_offpath_medians": float(np.nanmedian(g["offpath_rms_median"])),
                "case_min_lambda_median": float(np.nanmin(g["lambda_median"])) if np.any(np.isfinite(g["lambda_median"])) else np.nan,
                "case_max_lambda_median": float(np.nanmax(g["lambda_median"])) if np.any(np.isfinite(g["lambda_median"])) else np.nan,
            })
    pd.DataFrame(agg_rows).to_csv(outdir / "SHAPE_MAP_GLOBAL_AND_SURFACE.csv", index=False)

    macro_detail = pd.DataFrame(macro_complete_rows)
    # Keep detail reasonably small: only O/TP-anchored macroepisodes.
    macro_detail.to_csv(
        outdir / "OT_ANCHORED_OTHER_MACROEPISODES.csv.gz",
        index=False, compression="gzip"
    )

    macro_summary_rows = []
    for key, c in macro_summary_counter.items():
        surface, replicate, policy, seq = key
        macro_summary_rows.append({
            "surface": surface,
            "replicate": replicate,
            "policy": policy,
            "sequence_label": seq,
            **{k: int(v) for k, v in c.items()},
        })
    macro_summary_df = pd.DataFrame(macro_summary_rows)
    macro_summary_df.to_csv(outdir / "MACROEPISODE_COUNT_BY_CASE.csv", index=False)

    motion_summary_rows = []
    for key, c in motion_summary_counter.items():
        surface, replicate, policy, coverage = key
        n = int(c["motion_count"])
        motion_summary_rows.append({
            "surface": surface,
            "replicate": replicate,
            "policy": policy,
            "stable_pair_coverage_group": coverage,
            "motion_count": n,
            "overlaps_any_other_macroepisode": int(c["overlaps_any_other_macroepisode"]),
            "overlaps_any_other_macroepisode_fraction": float(c["overlaps_any_other_macroepisode"] / n) if n else np.nan,
            "overlaps_ot_anchored_other_macroepisode": int(c["overlaps_ot_anchored_other_macroepisode"]),
            "overlaps_ot_anchored_other_macroepisode_fraction": float(c["overlaps_ot_anchored_other_macroepisode"] / n) if n else np.nan,
        })
    motion_summary_df = pd.DataFrame(motion_summary_rows)
    motion_summary_df.to_csv(outdir / "MOTION_MACROEPISODE_OVERLAP_BY_CASE.csv", index=False)

    # Global mechanism-focused summary for O<->TP macroepisodes.
    seq_focus_rows = []
    if not macro_detail.empty:
        focus = macro_detail[macro_detail["sequence_label"].isin([
            "O_TO_OTHERSTAR_TO_TP",
            "TP_TO_OTHERSTAR_TO_O",
            "O_TO_OTHERSTAR_TO_O",
            "TP_TO_OTHERSTAR_TO_TP",
        ])]
        for (policy, seq), g in focus.groupby(["policy", "sequence_label"], dropna=False):
            has = g["has_cn6_and_cn7"].astype(bool)
            ordered = g["direction_consistent_cn6_cn7_order"].astype(bool)
            seq_focus_rows.append({
                "policy": policy,
                "sequence_label": seq,
                "macroepisode_count": int(len(g)),
                "median_duration_ps": float(np.nanmedian(g["duration_ps"])),
                "median_lambda_otp": float(np.nanmedian(g["lambda_otp_median"])),
                "median_offpath_rms": float(np.nanmedian(g["offpath_rms_median"])),
                "median_tp_side_minus_o_side_lambda": float(np.nanmedian(g["tp_side_minus_o_side_lambda"])) if np.any(np.isfinite(g["tp_side_minus_o_side_lambda"])) else np.nan,
                "median_tp_side_minus_o_side_cn7_fraction": float(np.nanmedian(g["tp_side_minus_o_side_cn7_fraction"])) if np.any(np.isfinite(g["tp_side_minus_o_side_cn7_fraction"])) else np.nan,
                "has_cn6_and_cn7_count": int(has.sum()),
                "direction_consistent_order_count": int((has & ordered).sum()),
                "direction_consistent_order_fraction_among_has_both": float((has & ordered).sum() / has.sum()) if has.sum() else np.nan,
                "overlaps_subsurface_motion_count": int(g["overlaps_subsurface_motion"].astype(bool).sum()),
                "overlaps_uncovered_subsurface_motion_count": int(g["overlaps_uncovered_subsurface_motion"].astype(bool).sum()),
            })
    pd.DataFrame(seq_focus_rows).to_csv(outdir / "OT_SEQUENCE_FOCUS_GLOBAL.csv", index=False)

    # Global motion summary.
    global_motion_rows = []
    if not motion_summary_df.empty:
        for (policy, cov), g in motion_summary_df.groupby(["policy", "stable_pair_coverage_group"], dropna=False):
            n = int(g["motion_count"].sum())
            a = int(g["overlaps_any_other_macroepisode"].sum())
            b = int(g["overlaps_ot_anchored_other_macroepisode"].sum())
            global_motion_rows.append({
                "policy": policy,
                "stable_pair_coverage_group": cov,
                "motion_count": n,
                "overlaps_any_other_macroepisode": a,
                "overlaps_any_other_macroepisode_fraction": float(a / n) if n else np.nan,
                "overlaps_ot_anchored_other_macroepisode": b,
                "overlaps_ot_anchored_other_macroepisode_fraction": float(b / n) if n else np.nan,
            })
    pd.DataFrame(global_motion_rows).to_csv(outdir / "MOTION_MACROEPISODE_OVERLAP_GLOBAL.csv", index=False)

    case_df = pd.DataFrame(case_integrity)
    case_df.to_csv(outdir / "SHAPE_MACROEPISODE_CASE_INTEGRITY.csv", index=False)

    expected_pairs = mechanism_status.get("adjacent_stable_pairs_catalogued")
    expected_motion = mechanism_status.get("significant_motion_episodes")
    event_context_expected_other = event_context_status.get("subsurface_OTHER_frames_recounted")
    event_context_expected_motion = event_context_status.get("motion_episode_context_rows")

    status = {
        "analysis": "SHAPE_MAP_PLUS_OTHER_MACROEPISODE",
        "scientific_status": "AUDIT_ONLY_NO_CLASSIFIER_REDEFINITION",
        "cases_complete": int((case_df["status"] == "PASS").sum()),
        "cases_expected": 30,
        "SHAPE_MAP": {
            "coordinate_name": "lambda_OTP_in_MECHANISM_pairwise_cosine_template_space",
            "lambda_semantics": "0=calibrated_O_template; 1=calibrated_TP_template; values may extend outside [0,1]",
            "offpath_semantics": "RMS perpendicular distance from the straight O--TP template line in the existing 15D pairwise-cosine descriptor space",
            "template_separation_rms": D,
            "not_CShM": True,
            "not_Bailar_twist_angle": True,
            "purpose": "test whether resolved non-O/TP configurations occupy a reproducible O--TP continuum or remain far off the O--TP interconversion corridor",
        },
        "MACROEPISODE": {
            "purpose": [
                "collapse residence-stable OTHER runs fragmented by NO_STABLE_RUN gaps without ever bridging through an accepted stable O or TP run",
                "recount O->OTHER*->O, O->OTHER*->TP, TP->OTHER*->O, TP->OTHER*->TP",
                "test CN6/CN7 temporal ordering across complete macroepisodes",
                "test whether CN7 and lambda_OTP are enriched on the TP-facing side",
                "quantify how many covered and uncovered subsurface motion episodes overlap OTHER macroepisodes",
                "test 30-case and five-facet robustness",
            ],
            "bridge_sensitivity_policies": [
                {"name": name, "bridge_ps": "UNLIMITED" if value is None else value}
                for name, value in bridge_policies
            ],
            "freeze_rule": "Interpret only trends that are qualitatively stable across bridge sensitivities; do not choose a bridge cutoff because it gives the preferred mechanism.",
        },
        "invariants": {
            "stable_pair_rows_read": int(total_stable_pairs),
            "mechanism_expected_stable_pairs": expected_pairs,
            "stable_pair_count_matches_mechanism": (
                int(total_stable_pairs) == int(expected_pairs) if expected_pairs is not None else None
            ),
            "motion_rows_read": int(total_motion),
            "mechanism_expected_motion_rows": expected_motion,
            "motion_count_matches_mechanism": (
                int(total_motion) == int(expected_motion) if expected_motion is not None else None
            ),
            "subsurface_motion_rows": int(total_subsurface_motion),
            "uncovered_subsurface_motion_rows": int(total_uncovered_subsurface_motion),
            "event_context_motion_episode_rows": event_context_expected_motion,
            "subsurface_OTHER_frames_recounted": int(total_other_frames),
            "event_context_expected_subsurface_OTHER_frames": event_context_expected_other,
            "other_frame_count_matches_event_context": (
                int(total_other_frames) == int(event_context_expected_other) if event_context_expected_other is not None else None
            ),
            "unassigned_OTHER_reason_frames": int(total_unassigned_other),
            "reason_partition_complete": bool(total_unassigned_other == 0),
        },
        "critical_semantics": {
            "O_TP_OTHER_UNRESOLVED_labels_unchanged": True,
            "geometric_CN_unchanged": True,
            "Fe_identity_unchanged": True,
            "motion_event_existence_unchanged": True,
            "SHAPE_MAP_is_diagnostic_coordinate_only": True,
            "MACROEPISODE_macroepisode_is_sequence_analysis_not_new_structural_state": True,
        },
    }
    write_json(outdir / "SHAPE_MACROEPISODE_STATUS.json", status)

    readme = """# FeC-Path O-TP shape-map + non-O/TP macroepisode audit

This analysis does NOT redefine O / TP / OTHER / UNRESOLVED and does NOT modify mechanism results.

## SHAPE_MAP — continuous O-TP shape-map audit

SHAPE_MAP uses the frozen calibrated O- and TP-template RMS distances in the
15-dimensional sorted pairwise-cosine descriptor space.

For template separation D, the diagnostic coordinate is:

lambda_OTP = (d_O^2 + D^2 - d_TP^2) / (2 D^2)

Thus lambda=0 at the calibrated O template and lambda=1 at the calibrated TP template.
The perpendicular RMS distance from the straight template line is also reported.

This coordinate is project-specific. It is NOT a SHAPE continuous-shape-measure
(CShM) value and is NOT a Bailar twist angle. It is used only to test whether the
resolved non-O/TP population forms a reproducible corridor between the existing
calibrated O and TP references.

## MACROEPISODE — OTHER macroepisodes

MACROEPISODE keeps the original residence-stable state graph intact, then performs a read-only
sequence analysis. Consecutive stable OTHER runs may be merged across zero-valued
NO_STABLE_RUN gaps, but never across an accepted stable O or TP run.

No single bridge threshold is assumed to be physically correct. Results are reported
for the source hysteresis value and 0.05/0.10/0.20/0.50 ps plus an unlimited
NO_STABLE_STATE bridge diagnostic. Only trends robust across these policies should
enter a scientific freeze.

MACROEPISODE answers:
1. O->OTHER*->O / O->OTHER*->TP / TP->OTHER*->O / TP->OTHER*->TP counts.
2. Whether O->TP direction shows CN6->CN7 preference and TP->O shows the reverse.
3. Whether the TP-facing side has larger lambda_OTP and higher CN7 occupancy.
4. How many covered and uncovered subsurface significant-motion episodes overlap
   OTHER macroepisodes.
5. Whether these trends are consistent over 30 cases and five facets.

The asterisk in OTHER* means a macroepisode, not a new structural-state label.
"""
    (outdir / "README.md").write_text(readme, encoding="utf-8")

    hashes = {}
    for p in sorted(outdir.iterdir()):
        if p.is_file() and p.name != "SHAPE_MACROEPISODE_SHA256_MANIFEST.json":
            hashes[p.name] = {"sha256": sha256_file(p), "size_bytes": p.stat().st_size}
    write_json(outdir / "SHAPE_MACROEPISODE_SHA256_MANIFEST.json", hashes)

    print(json.dumps(status, indent=2, ensure_ascii=False))
    print(f"SHAPE_MACROEPISODE_OUTPUT={outdir}")
    print("SHAPE_MACROEPISODE=PASS", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
