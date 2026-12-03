#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
import math
import shutil
from collections import Counter
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd

from ..core.baseline import load_config
from ..core.topology import LABEL_O, LABEL_OTHER, LABEL_TP, LABEL_UNRESOLVED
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


def sha_id(*parts: Any) -> str:
    return "EVENT_CONTEXT" + hashlib.sha1("|".join(map(str, parts)).encode()).hexdigest()[:16].upper()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write_json(path: Path, data: Any) -> None:
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def bool_series(s: pd.Series) -> pd.Series:
    if pd.api.types.is_bool_dtype(s):
        return s.fillna(False)
    return s.astype(str).str.strip().str.lower().isin({"true", "1", "yes", "y"})


def fnum(x: Any, default: float = np.nan) -> float:
    try:
        v = float(x)
        return v
    except Exception:
        return default


def resolve_inputs(output: Path) -> dict[str, Path]:
    manifest = json.loads((output / "RUN_MANIFEST.json").read_text(encoding="utf-8"))
    inputs = manifest.get("inputs", {})
    defaults = {
        "descriptor_dir": output / "01_fresh_descriptors",
        "sidecar_dir": output / "04_endpoint_core" / "sidecars",
        "endpoint_graph_dir": output / "05_direct_endpoint_graph",
    }

    def resolve(name: str) -> Path:
        raw = inputs.get(name)
        candidates: list[Path] = []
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

    return {name: resolve(name) for name in defaults}


def run_segments_nonzero(series: np.ndarray) -> list[tuple[int, int, int]]:
    a = np.asarray(series, dtype=np.int8)
    out = []
    i = 0
    while i < len(a):
        state = int(a[i])
        j = i + 1
        while j < len(a) and int(a[j]) == state:
            j += 1
        if state != 0:
            out.append((state, i, j - 1))
        i = j
    return out


def mode_value(values: list[str], default: str = "NONE") -> tuple[str, float]:
    vals = [str(v) for v in values if str(v) not in {"", "nan", "None"}]
    if not vals:
        return default, 0.0
    value, count = Counter(vals).most_common(1)[0]
    return value, count / len(vals)


def median_or_nan(a: np.ndarray) -> float:
    x = np.asarray(a, dtype=float)
    x = x[np.isfinite(x)]
    return float(np.median(x)) if len(x) else np.nan


def mean_or_nan(a: np.ndarray) -> float:
    x = np.asarray(a, dtype=float)
    x = x[np.isfinite(x)]
    return float(np.mean(x)) if len(x) else np.nan


def frac(mask: np.ndarray) -> float:
    m = np.asarray(mask, dtype=bool)
    return float(np.mean(m)) if len(m) else 0.0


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


def pair_value(row: pd.Series | None, key: str, default: Any = "") -> Any:
    if row is None:
        return default
    if key not in row.index:
        return default
    v = row[key]
    if pd.isna(v):
        return default
    return v


def summarize_lifetimes(df: pd.DataFrame) -> pd.DataFrame:
    cols = [
        "scope", "dominant_other_reason", "dominant_shell_family",
        "run_count", "total_residence_ps", "median_residence_ps",
        "p90_residence_ps", "p99_residence_ps",
        "fraction_ge_0p10_ps", "fraction_ge_0p20_ps", "fraction_ge_0p50_ps",
        "median_q4", "median_o_template_rms_A", "median_tp_template_rms_A",
        "median_d7_A",
    ]
    if df.empty:
        return pd.DataFrame(columns=cols)

    frames = []
    scopes = [
        ("ALL_OTHER_STABLE_RUNS", df),
        ("SUBSURFACE_BY_MEDIAN", df[bool_series(df["subsurface_by_median"])]),
    ]
    for scope, sub0 in scopes:
        if sub0.empty:
            continue
        for keys, g in sub0.groupby(["dominant_other_reason", "dominant_shell_family"], dropna=False):
            d = np.asarray(g["residence_ps"], dtype=float)
            frames.append({
                "scope": scope,
                "dominant_other_reason": keys[0],
                "dominant_shell_family": keys[1],
                "run_count": int(len(g)),
                "total_residence_ps": float(np.nansum(d)),
                "median_residence_ps": float(np.nanmedian(d)),
                "p90_residence_ps": float(np.nanpercentile(d, 90)),
                "p99_residence_ps": float(np.nanpercentile(d, 99)),
                "fraction_ge_0p10_ps": float(np.mean(d >= 0.10 - 1e-12)),
                "fraction_ge_0p20_ps": float(np.mean(d >= 0.20 - 1e-12)),
                "fraction_ge_0p50_ps": float(np.mean(d >= 0.50 - 1e-12)),
                "median_q4": float(np.nanmedian(g["q4_median"])),
                "median_o_template_rms_A": float(np.nanmedian(g["o_template_rms_median_A"])),
                "median_tp_template_rms_A": float(np.nanmedian(g["tp_template_rms_median_A"])),
                "median_d7_A": float(np.nanmedian(g["d7_median_A"])),
            })
    return pd.DataFrame(frames, columns=cols).sort_values(
        ["scope", "run_count"], ascending=[True, False]
    )


def summarize_sequences(df: pd.DataFrame) -> pd.DataFrame:
    cols = [
        "sequence_label", "run_count", "both_transition_pairs_present",
        "both_events_exist_count", "both_primary_pair_quality_count",
        "subsurface_by_median_count", "median_other_residence_ps",
        "has_cn6_and_cn7_count", "first6_last7_count", "first7_last6_count",
        "ordered_first_cn6_before_cn7_count", "ordered_first_cn7_before_cn6_count",
    ]
    if df.empty:
        return pd.DataFrame(columns=cols)
    rows = []
    for label, g in df.groupby("sequence_label", dropna=False):
        rows.append({
            "sequence_label": label,
            "run_count": int(len(g)),
            "both_transition_pairs_present": int(bool_series(g["both_transition_pairs_present"]).sum()),
            "both_events_exist_count": int(bool_series(g["both_events_exist"]).sum()),
            "both_primary_pair_quality_count": int(bool_series(g["both_primary_pair_quality"]).sum()),
            "subsurface_by_median_count": int(bool_series(g["subsurface_by_median"]).sum()),
            "median_other_residence_ps": float(np.nanmedian(g["residence_ps"])),
            "has_cn6_and_cn7_count": int(bool_series(g["has_cn6_and_cn7"]).sum()),
            "first6_last7_count": int(bool_series(g["first_resolved_cn6_last_resolved_cn7"]).sum()),
            "first7_last6_count": int(bool_series(g["first_resolved_cn7_last_resolved_cn6"]).sum()),
            "ordered_first_cn6_before_cn7_count": int(bool_series(g["first_cn6_before_first_cn7"]).sum()),
            "ordered_first_cn7_before_cn6_count": int(bool_series(g["first_cn7_before_first_cn6"]).sum()),
        })
    return pd.DataFrame(rows, columns=cols).sort_values("run_count", ascending=False)


def summarize_motion(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    summary_cols = ["scope", "metric", "count", "fraction"]
    reason_cols = ["scope", "stable_pair_overlap", "dominant_other_reason", "episode_count", "fraction_within_overlap_group"]
    if df.empty:
        return pd.DataFrame(columns=summary_cols), pd.DataFrame(columns=reason_cols)

    out = []
    scopes = [
        ("ALL_MOTION", df),
        ("SUBSURFACE_MOTION", df[bool_series(df["subsurface_motion_episode"])]),
    ]
    for scope, g in scopes:
        if g.empty:
            continue
        n = len(g)
        overlap = bool_series(g["overlaps_any_gap_qualified_stable_pair_path"])
        contains = bool_series(g["contains_OTHER"])
        metrics = {
            "episodes": n,
            "stable_pair_overlap": int(overlap.sum()),
            "not_stable_pair_overlap": int((~overlap).sum()),
            "contains_OTHER": int(contains.sum()),
            "stable_pair_overlap_and_contains_OTHER": int((overlap & contains).sum()),
            "not_overlap_but_contains_OTHER": int((~overlap & contains).sum()),
            "not_overlap_and_no_OTHER": int((~overlap & ~contains).sum()),
        }
        for metric, count in metrics.items():
            out.append({"scope": scope, "metric": metric, "count": int(count), "fraction": float(count / n)})

    reason_rows = []
    for scope, g0 in scopes:
        if g0.empty:
            continue
        for ov_value, g in g0.groupby(bool_series(g0["overlaps_any_gap_qualified_stable_pair_path"])):
            gg = g[bool_series(g["contains_OTHER"])]
            if gg.empty:
                continue
            counts = gg["dominant_other_reason"].value_counts(dropna=False)
            denom = int(counts.sum())
            for reason, count in counts.items():
                reason_rows.append({
                    "scope": scope,
                    "stable_pair_overlap": bool(ov_value),
                    "dominant_other_reason": reason,
                    "episode_count": int(count),
                    "fraction_within_overlap_group": float(count / denom),
                })
    return (
        pd.DataFrame(out, columns=summary_cols),
        pd.DataFrame(reason_rows, columns=reason_cols).sort_values(
            ["scope", "stable_pair_overlap", "episode_count"], ascending=[True, False, False]
        ),
    )


def main() -> int:
    ap = argparse.ArgumentParser(
        description="FeC-Path read-only event-conditioned analysis of resolved non-O/TP configurations."
    )
    ap.add_argument("--output", required=True, help="Existing FeC-Path output root")
    ap.add_argument("--package", required=True, help="FeC-Path software package root")
    ap.add_argument("--outdir", default=None, help="Default: OUTPUT/event_context")
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()

    output = Path(args.output).expanduser().resolve()
    package = Path(args.package).expanduser().resolve()
    outdir = Path(args.outdir).expanduser().resolve() if args.outdir else output / "event_context"
    mechanism = output / "mechanism"
    non_otp = output / "non_otp_structure"

    if not output.is_dir():
        raise FileNotFoundError(output)
    if not package.is_dir():
        raise FileNotFoundError(package)
    if not mechanism.is_dir():
        raise FileNotFoundError(f"Missing mechanism results: {mechanism}")
    if outdir.exists():
        if args.overwrite:
            shutil.rmtree(outdir)
        elif any(outdir.iterdir()):
            raise FileExistsError(f"{outdir} already exists; use --overwrite if intentional")
    outdir.mkdir(parents=True, exist_ok=True)

    config = load_config(package)
    manifest = json.loads((output / "RUN_MANIFEST.json").read_text(encoding="utf-8"))
    calibration = manifest.get("calibration")
    if not isinstance(calibration, dict):
        raise KeyError("RUN_MANIFEST.json missing calibration")
    paths = resolve_inputs(output)
    depth_threshold = float(config["kinetics"]["primary_threshold_layers"])

    status_path = mechanism / "MECHANISM_STATUS.json"
    mechanism_status = json.loads(status_path.read_text(encoding="utf-8")) if status_path.is_file() else {}
    structure_status_path = non_otp / "NON_OTP_STATUS.json"
    structure_status = json.loads(structure_status_path.read_text(encoding="utf-8")) if structure_status_path.is_file() else {}

    run_rows: list[dict[str, Any]] = []
    motion_rows_all: list[dict[str, Any]] = []
    case_rows: list[dict[str, Any]] = []

    pair_rows_total = 0
    motion_rows_total = 0
    subsurface_other_frames_total = 0
    unassigned_other_reason_frames = 0

    for case_idx, (surface, replicate) in enumerate(CASES, start=1):
        print(f"[EVENT_CONTEXT] case {case_idx:02d}/30 {surface} {replicate}", flush=True)

        descriptor = paths["descriptor_dir"] / f"{surface}__{replicate}.h5"
        sidecar = paths["sidecar_dir"] / f"{surface}__{replicate}__core_topology.h5"
        endpoint = paths["endpoint_graph_dir"] / f"{surface}__{replicate}__endpoint_graph.h5"
        pair_file = mechanism / "partitions" / f"{surface}__{replicate}__stable_pairs_mechanism.csv.gz"
        motion_file = mechanism / "partitions" / f"{surface}__{replicate}__motion_mechanism.csv.gz"

        missing = [str(p) for p in [descriptor, sidecar, endpoint, pair_file, motion_file] if not p.is_file()]
        if missing:
            raise FileNotFoundError(f"Missing EVENT_CONTEXT inputs for {surface} {replicate}: {missing}")

        with h5py.File(descriptor, "r") as hd, h5py.File(sidecar, "r") as hs, h5py.File(endpoint, "r") as he:
            time_ps = np.asarray(hd["time_ps"][:], dtype=float)
            depth = np.asarray(hd["depth_layers"][:], dtype=np.float32)
            distances = np.asarray(hd["neighbor_distances_A"][:, :, :8], dtype=np.float32)
            frame_class = np.asarray(hs["endpoint_frame_class"][:], dtype=np.int8)
            shell_cn = np.asarray(hs["shell_candidate_cn"][:], dtype=np.int8)
            q4 = np.asarray(hs["q4_selected_six_core"][:], dtype=np.float32)
            o_rms = np.asarray(hs["o_template_rms"][:], dtype=np.float32)
            tp_rms = np.asarray(hs["tp_template_rms"][:], dtype=np.float32)
            stable = np.asarray(he["stable_endpoint_state_with_other"][:], dtype=np.int8)

        if not (frame_class.shape == shell_cn.shape == q4.shape == o_rms.shape == tp_rms.shape == stable.shape == depth.shape):
            raise ValueError(f"Shape mismatch in {surface} {replicate}")

        dt = float(np.nanmedian(np.diff(time_ps))) if len(time_ps) > 1 else 0.01
        subsurface = np.isfinite(depth) & (depth >= depth_threshold - 1e-12)
        other_reason = other_reason_labels(frame_class, q4, o_rms, tp_rms, calibration)

        case_sub_other = int(np.count_nonzero(subsurface & (frame_class == int(LABEL_OTHER))))
        case_unassigned = int(np.count_nonzero(
            subsurface & (frame_class == int(LABEL_OTHER)) & (other_reason == "OTHER_REASON_UNASSIGNED")
        ))
        subsurface_other_frames_total += case_sub_other
        unassigned_other_reason_frames += case_unassigned

        pairs = pd.read_csv(pair_file, low_memory=False)
        motion = pd.read_csv(motion_file, low_memory=False)
        pair_rows_total += len(pairs)
        motion_rows_total += len(motion)

        pair_lookup: dict[tuple[int, int, int], pd.Series] = {}
        for _, pr in pairs.iterrows():
            key = (
                int(pr["carbon_local_index"]),
                int(pr["source_end_frame"]),
                int(pr["destination_start_frame"]),
            )
            pair_lookup[key] = pr

        case_run_count = 0
        case_sub_run_count = 0

        for carbon in range(stable.shape[1]):
            runs = run_segments_nonzero(stable[:, carbon])
            for pos, (state, start, end) in enumerate(runs):
                if state != int(LABEL_OTHER):
                    continue

                prev_run = runs[pos - 1] if pos > 0 else None
                next_run = runs[pos + 1] if pos + 1 < len(runs) else None
                prev_label = STABLE_LABEL.get(prev_run[0], "OTHER_STATE") if prev_run else "BEGIN"
                next_label = STABLE_LABEL.get(next_run[0], "OTHER_STATE") if next_run else "END"

                incoming = None
                if prev_run is not None:
                    incoming = pair_lookup.get((carbon, int(prev_run[2]), int(start)))
                outgoing = None
                if next_run is not None:
                    outgoing = pair_lookup.get((carbon, int(end), int(next_run[1])))

                sl = slice(start, end + 1)
                fc = frame_class[sl, carbon]
                scn = shell_cn[sl, carbon]
                rs = other_reason[sl, carbon]
                dep = np.asarray(depth[sl, carbon], dtype=float)
                other_mask = fc == int(LABEL_OTHER)
                reason_values = rs[other_mask].tolist()
                dominant_reason, dominant_reason_fraction = mode_value(reason_values, "NO_FRAME_OTHER")

                resolved = scn[other_mask]
                shell_values = [f"CN{int(v)}" if int(v) in (5, 6, 7) else "CN_UNRESOLVED" for v in resolved]
                dominant_shell, dominant_shell_fraction = mode_value(shell_values, "NO_FRAME_OTHER")

                resolved67_positions = np.flatnonzero(other_mask & np.isin(scn, [6, 7]))
                first_cn = int(scn[resolved67_positions[0]]) if len(resolved67_positions) else 0
                last_cn = int(scn[resolved67_positions[-1]]) if len(resolved67_positions) else 0

                p6 = np.flatnonzero(other_mask & (scn == 6))
                p7 = np.flatnonzero(other_mask & (scn == 7))
                has6 = len(p6) > 0
                has7 = len(p7) > 0

                d6 = distances[sl, carbon, 5][other_mask]
                d7 = distances[sl, carbon, 6][other_mask]
                d8 = distances[sl, carbon, 7][other_mask]
                cn7_mask_local = other_mask & (scn == 7)
                d7_cn7 = distances[sl, carbon, 6][cn7_mask_local]

                depth_median = median_or_nan(dep)
                subsurface_by_median = bool(np.isfinite(depth_median) and depth_median >= depth_threshold - 1e-12)

                incoming_exists = bool(pair_value(incoming, "event_exists_independent_of_gateway", False))
                outgoing_exists = bool(pair_value(outgoing, "event_exists_independent_of_gateway", False))
                incoming_primary = bool(pair_value(incoming, "primary_pair_quality", False))
                outgoing_primary = bool(pair_value(outgoing, "primary_pair_quality", False))
                # Correct string-parsed booleans if needed.
                if incoming is not None:
                    incoming_exists = str(pair_value(incoming, "event_exists_independent_of_gateway", False)).lower() in {"true", "1"}
                    incoming_primary = str(pair_value(incoming, "primary_pair_quality", False)).lower() in {"true", "1"}
                if outgoing is not None:
                    outgoing_exists = str(pair_value(outgoing, "event_exists_independent_of_gateway", False)).lower() in {"true", "1"}
                    outgoing_primary = str(pair_value(outgoing, "primary_pair_quality", False)).lower() in {"true", "1"}

                row = {
                    "other_run_id": sha_id(surface, replicate, carbon, start, end, "OTHER_RUN"),
                    "surface": surface,
                    "replicate": replicate,
                    "carbon_local_index": carbon,
                    "start_frame": int(start),
                    "end_frame": int(end),
                    "start_time_ps": float(time_ps[start]),
                    "end_time_ps": float(time_ps[end]),
                    "residence_ps": float((end - start + 1) * dt),
                    "depth_median_layers": depth_median,
                    "subsurface_fraction": frac(subsurface[sl, carbon]),
                    "subsurface_by_median": subsurface_by_median,
                    "frame_other_fraction_within_stable_other_run": frac(other_mask),
                    "dominant_other_reason": dominant_reason,
                    "dominant_other_reason_fraction": dominant_reason_fraction,
                    "dominant_shell_family": dominant_shell,
                    "dominant_shell_fraction": dominant_shell_fraction,
                    "other_cn6_fraction": frac(scn[other_mask] == 6) if np.any(other_mask) else 0.0,
                    "other_cn7_fraction": frac(scn[other_mask] == 7) if np.any(other_mask) else 0.0,
                    "q4_median": median_or_nan(q4[sl, carbon][other_mask]),
                    "o_template_rms_median_A": median_or_nan(o_rms[sl, carbon][other_mask]),
                    "tp_template_rms_median_A": median_or_nan(tp_rms[sl, carbon][other_mask]),
                    "d6_median_A": median_or_nan(d6),
                    "d7_median_A": median_or_nan(d7),
                    "d8_median_A": median_or_nan(d8),
                    "cn7_frame_count": int(np.count_nonzero(cn7_mask_local)),
                    "cn7_d7_le_2p8_fraction": frac(d7_cn7 <= 2.8 + 1e-12) if len(d7_cn7) else np.nan,
                    "cn7_d7_le_3p0_fraction": frac(d7_cn7 <= 3.0 + 1e-12) if len(d7_cn7) else np.nan,
                    "cn7_d7_le_3p2_fraction": frac(d7_cn7 <= 3.2 + 1e-12) if len(d7_cn7) else np.nan,
                    "first_resolved_shell_cn": first_cn,
                    "last_resolved_shell_cn": last_cn,
                    "has_cn6_and_cn7": bool(has6 and has7),
                    "first_resolved_cn6_last_resolved_cn7": bool(first_cn == 6 and last_cn == 7),
                    "first_resolved_cn7_last_resolved_cn6": bool(first_cn == 7 and last_cn == 6),
                    "first_cn6_before_first_cn7": bool(has6 and has7 and p6[0] < p7[0]),
                    "first_cn7_before_first_cn6": bool(has6 and has7 and p7[0] < p6[0]),
                    "previous_stable_state": prev_label,
                    "next_stable_state": next_label,
                    "sequence_label": f"{prev_label}_TO_OTHER_TO_{next_label}",
                    "incoming_pair_id": pair_value(incoming, "pair_id", ""),
                    "outgoing_pair_id": pair_value(outgoing, "pair_id", ""),
                    "incoming_state_pair": pair_value(incoming, "state_pair", ""),
                    "outgoing_state_pair": pair_value(outgoing, "state_pair", ""),
                    "incoming_gateway": pair_value(incoming, "geometric_gateway_family", ""),
                    "outgoing_gateway": pair_value(outgoing, "geometric_gateway_family", ""),
                    "incoming_identity": pair_value(incoming, "identity_family", ""),
                    "outgoing_identity": pair_value(outgoing, "identity_family", ""),
                    "incoming_event_exists": incoming_exists,
                    "outgoing_event_exists": outgoing_exists,
                    "incoming_primary_pair_quality": incoming_primary,
                    "outgoing_primary_pair_quality": outgoing_primary,
                    "both_transition_pairs_present": bool(incoming is not None and outgoing is not None),
                    "both_events_exist": bool(incoming is not None and outgoing is not None and incoming_exists and outgoing_exists),
                    "both_primary_pair_quality": bool(incoming is not None and outgoing is not None and incoming_primary and outgoing_primary),
                }
                run_rows.append(row)
                case_run_count += 1
                case_sub_run_count += int(subsurface_by_median)

        # Motion-conditioned frame-state / OTHER characterization.
        for _, mr in motion.iterrows():
            carbon = int(mr["carbon_local_index"])
            start = max(0, int(mr["start_frame"]))
            end = min(frame_class.shape[0] - 1, int(mr["end_frame"]))
            sl = slice(start, end + 1)
            fc = frame_class[sl, carbon]
            scn = shell_cn[sl, carbon]
            rs = other_reason[sl, carbon]
            other_mask = fc == int(LABEL_OTHER)
            reasons = rs[other_mask].tolist()
            dominant_reason, dominant_reason_fraction = mode_value(reasons, "NO_OTHER")
            shell_values = [f"CN{int(v)}" if int(v) in (5, 6, 7) else "CN_UNRESOLVED" for v in scn[other_mask]]
            dominant_shell, dominant_shell_fraction = mode_value(shell_values, "NO_OTHER")

            motion_rows_all.append({
                "motion_episode_id": mr["motion_episode_id"],
                "surface": surface,
                "replicate": replicate,
                "carbon_local_index": carbon,
                "start_frame": start,
                "end_frame": end,
                "duration_ps": fnum(mr.get("duration_ps")),
                "subsurface_motion_episode": str(mr.get("subsurface_motion_episode", False)).lower() in {"true", "1"},
                "anchor_pair": mr.get("anchor_pair", ""),
                "source_anchor_state": mr.get("source_anchor_state", ""),
                "destination_anchor_state": mr.get("destination_anchor_state", ""),
                "overlaps_any_gap_qualified_stable_pair_path": str(
                    mr.get("overlaps_any_gap_qualified_stable_pair_path", False)
                ).lower() in {"true", "1"},
                "overlapping_stable_pair_count": int(mr.get("overlapping_stable_pair_count", 0)),
                "overlapping_state_pairs": mr.get("overlapping_state_pairs", ""),
                "frame_O_fraction": frac(fc == int(LABEL_O)),
                "frame_TP_fraction": frac(fc == int(LABEL_TP)),
                "frame_OTHER_fraction": frac(other_mask),
                "frame_UNRESOLVED_fraction": frac(fc == int(LABEL_UNRESOLVED)),
                "contains_OTHER": bool(np.any(other_mask)),
                "other_frame_count": int(np.count_nonzero(other_mask)),
                "dominant_other_reason": dominant_reason,
                "dominant_other_reason_fraction": dominant_reason_fraction,
                "dominant_other_shell_family": dominant_shell,
                "dominant_other_shell_fraction": dominant_shell_fraction,
                "other_cn6_fraction": frac(scn[other_mask] == 6) if np.any(other_mask) else 0.0,
                "other_cn7_fraction": frac(scn[other_mask] == 7) if np.any(other_mask) else 0.0,
                "other_q4_median": median_or_nan(q4[sl, carbon][other_mask]),
                "other_o_template_rms_median_A": median_or_nan(o_rms[sl, carbon][other_mask]),
                "other_tp_template_rms_median_A": median_or_nan(tp_rms[sl, carbon][other_mask]),
            })

        case_rows.append({
            "surface": surface,
            "replicate": replicate,
            "n_frames": int(frame_class.shape[0]),
            "n_carbons": int(frame_class.shape[1]),
            "subsurface_OTHER_frames": case_sub_other,
            "unassigned_OTHER_reason_frames": case_unassigned,
            "stable_pair_rows": int(len(pairs)),
            "motion_episode_rows": int(len(motion)),
            "stable_OTHER_runs": int(case_run_count),
            "subsurface_stable_OTHER_runs_by_median": int(case_sub_run_count),
            "status": "PASS",
        })

    runs = pd.DataFrame(run_rows)
    motions = pd.DataFrame(motion_rows_all)
    cases = pd.DataFrame(case_rows)

    runs.to_csv(outdir / "OTHER_RESIDENCE_RUN_CATALOG.csv.gz", index=False, compression="gzip")
    motions.to_csv(outdir / "OTHER_MOTION_EPISODE_CONTEXT.csv.gz", index=False, compression="gzip")
    cases.to_csv(outdir / "EVENT_CONTEXT_CASE_INTEGRITY.csv", index=False)

    lifetime_summary = summarize_lifetimes(runs)
    lifetime_summary.to_csv(outdir / "OTHER_RESIDENCE_LIFETIME_SUMMARY.csv", index=False)

    sequence_summary = summarize_sequences(runs)
    sequence_summary.to_csv(outdir / "OTHER_SEQUENCE_SUMMARY.csv", index=False)

    seq_mech_cols = [
        "sequence_label", "incoming_gateway", "outgoing_gateway",
        "incoming_identity", "outgoing_identity", "sequence_count",
    ]
    if not runs.empty:
        seq_mech = (
            runs[bool_series(runs["both_events_exist"])]
            .groupby(
                ["sequence_label", "incoming_gateway", "outgoing_gateway", "incoming_identity", "outgoing_identity"],
                dropna=False,
                as_index=False,
            )
            .size()
            .rename(columns={"size": "sequence_count"})
            .sort_values("sequence_count", ascending=False)
        )
    else:
        seq_mech = pd.DataFrame(columns=seq_mech_cols)
    seq_mech.to_csv(outdir / "OTHER_SEQUENCE_MECHANISM_SUMMARY.csv", index=False)

    cn_order_cols = [
        "sequence_label", "subsurface_by_median", "has_cn6_and_cn7",
        "first_resolved_shell_cn", "last_resolved_shell_cn", "run_count",
    ]
    if not runs.empty:
        cn_order = (
            runs.groupby(
                ["sequence_label", "subsurface_by_median", "has_cn6_and_cn7",
                 "first_resolved_shell_cn", "last_resolved_shell_cn"],
                dropna=False,
                as_index=False,
            )
            .size()
            .rename(columns={"size": "run_count"})
            .sort_values("run_count", ascending=False)
        )
    else:
        cn_order = pd.DataFrame(columns=cn_order_cols)
    cn_order.to_csv(outdir / "OTHER_CN_ORDERING_SUMMARY.csv", index=False)

    motion_summary, motion_reason = summarize_motion(motions)
    motion_summary.to_csv(outdir / "OTHER_MOTION_COVERAGE_SUMMARY.csv", index=False)
    motion_reason.to_csv(outdir / "OTHER_MOTION_REASON_BY_COVERAGE.csv", index=False)

    # Surface-level headline table.
    surface_rows = []
    for surface in sorted(cases["surface"].unique()):
        rg = runs[runs["surface"] == surface]
        mg = motions[motions["surface"] == surface]
        msg = mg[bool_series(mg["subsurface_motion_episode"])] if not mg.empty else mg
        overlap = bool_series(msg["overlaps_any_gap_qualified_stable_pair_path"]) if not msg.empty else pd.Series(dtype=bool)
        contains = bool_series(msg["contains_OTHER"]) if not msg.empty else pd.Series(dtype=bool)
        surface_rows.append({
            "surface": surface,
            "stable_OTHER_runs": int(len(rg)),
            "subsurface_stable_OTHER_runs_by_median": int(bool_series(rg["subsurface_by_median"]).sum()) if not rg.empty else 0,
            "TP_LIKE_Q4__TP_TEMPLATE_RMS_FAIL_dominant_runs": int(
                (rg["dominant_other_reason"] == "TP_LIKE_Q4__TP_TEMPLATE_RMS_FAIL").sum()
            ) if not rg.empty else 0,
            "first6_last7_runs": int(bool_series(rg["first_resolved_cn6_last_resolved_cn7"]).sum()) if not rg.empty else 0,
            "subsurface_motion_episodes": int(len(msg)),
            "subsurface_motion_overlap_count": int(overlap.sum()) if len(overlap) else 0,
            "subsurface_motion_overlap_fraction": float(overlap.mean()) if len(overlap) else np.nan,
            "subsurface_motion_contains_OTHER_count": int(contains.sum()) if len(contains) else 0,
            "subsurface_motion_contains_OTHER_fraction": float(contains.mean()) if len(contains) else np.nan,
            "uncovered_subsurface_motion_contains_OTHER_count": int((~overlap & contains).sum()) if len(overlap) else 0,
        })
    pd.DataFrame(surface_rows).to_csv(outdir / "OTHER_EVENT_CONDITIONED_BY_SURFACE.csv", index=False)

    expected_pairs = mechanism_status.get("adjacent_stable_pairs_catalogued")
    expected_motion = mechanism_status.get("significant_motion_episodes")
    expected_structure_other = structure_status.get("subsurface_OTHER_frames_recounted")

    status = {
        "analysis": "OTHER_EVENT_CONTEXT",
        "policy": "READ_ONLY_DIAGNOSTIC_NO_RELABELING_NO_FORCED_CLUSTERING",
        "source_mechanism_dir": str(mechanism),
        "source_non_otp_dir": str(non_otp) if non_otp.is_dir() else None,
        "cases_complete": int((cases["status"] == "PASS").sum()),
        "cases_expected": 30,
        "stable_pair_rows_read": int(pair_rows_total),
        "mechanism_expected_adjacent_stable_pairs": expected_pairs,
        "stable_pair_count_matches_mechanism": (
            int(pair_rows_total) == int(expected_pairs) if expected_pairs is not None else None
        ),
        "motion_episode_rows_read": int(motion_rows_total),
        "mechanism_expected_motion_episodes": expected_motion,
        "motion_count_matches_mechanism": (
            int(motion_rows_total) == int(expected_motion) if expected_motion is not None else None
        ),
        "subsurface_OTHER_frames_recounted": int(subsurface_other_frames_total),
        "non_otp_expected_subsurface_OTHER_frames": expected_structure_other,
        "other_frame_count_matches_non_otp": (
            int(subsurface_other_frames_total) == int(expected_structure_other)
            if expected_structure_other is not None else None
        ),
        "unassigned_OTHER_reason_frames": int(unassigned_other_reason_frames),
        "reason_partition_complete": bool(unassigned_other_reason_frames == 0),
        "stable_OTHER_runs_catalogued": int(len(runs)),
        "subsurface_stable_OTHER_runs_by_median": int(bool_series(runs["subsurface_by_median"]).sum()) if not runs.empty else 0,
        "other_sequences_with_both_events_exist": int(bool_series(runs["both_events_exist"]).sum()) if not runs.empty else 0,
        "motion_episode_context_rows": int(len(motions)),
        "scientific_interpretation_gate": (
            "Do not promote an OTHER subset to a named structural state from EVENT_CONTEXT alone. "
            "Use residence persistence + event-conditioned enrichment + sequence connectivity + "
            "replicate/facet consistency + existing Q4/template/shell physicality sensitivity together."
        ),
        "critical_semantics": {
            "O_TP_OTHER_labels_unchanged": True,
            "geometric_CN_not_redefined": True,
            "Fe_identity_not_recomputed": True,
            "motion_event_existence_not_redefined": True,
            "EVENT_CONTEXT_purpose": "condition existing OTHER characterization on residence, motion, and adjacent-event sequence context",
        },
    }
    write_json(outdir / "EVENT_CONTEXT_STATUS.json", status)

    readme = """# FeC-Path event-conditioned non-O/TP analysis

This layer is read-only and diagnostic.

It does **not** relabel O / TP / OTHER / UNRESOLVED, does not alter geometric CN,
does not recompute Fe identity, and does not redefine carbon-motion event existence.

Outputs:
- OTHER_RESIDENCE_RUN_CATALOG.csv.gz
  Residence-stable OTHER runs with descriptor, shell, physicality, previous/next stable-state,
  and incoming/outgoing integrated event mechanism context.
- OTHER_RESIDENCE_LIFETIME_SUMMARY.csv
  Persistence statistics by dominant OTHER reason and dominant shell.
- OTHER_SEQUENCE_SUMMARY.csv
  O/TP/OTHER sequence connectivity through a residence-stable OTHER run.
- OTHER_SEQUENCE_MECHANISM_SUMMARY.csv
  Incoming/outgoing geometric gateway and Fe-identity context for sequences whose two adjacent events exist.
- OTHER_CN_ORDERING_SUMMARY.csv
  Diagnostic CN6/CN7 first/last ordering inside residence-stable OTHER runs.
- OTHER_MOTION_EPISODE_CONTEXT.csv.gz
  Existing significant-motion episodes annotated with frame-level O/TP/OTHER/UNRESOLVED fractions
  and the dominant OTHER reason/shell during the episode.
- OTHER_MOTION_COVERAGE_SUMMARY.csv
  Covered/uncovered motion versus whether the episode actually contains OTHER.
- OTHER_MOTION_REASON_BY_COVERAGE.csv
  Dominant OTHER reasons in covered versus uncovered motion.
- OTHER_EVENT_CONDITIONED_BY_SURFACE.csv
  Facet-level headline diagnostics.
- EVENT_CONTEXT_CASE_INTEGRITY.csv
  30-case row-count and reason-partition checks.
- EVENT_CONTEXT_STATUS.json
  Invariant checks and scientific interpretation gate.

Interpretation policy:
EVENT_CONTEXT may show whether migration-active OTHER is persistent, sequence-connected, and enriched in
specific structural branches. It must not, by itself, promote an OTHER subset to a new named state.
"""
    (outdir / "README_OTHER_EVENT_CONTEXT.md").write_text(readme, encoding="utf-8")

    # Manifest last, after all primary outputs exist.
    hashes = {}
    for p in sorted(outdir.iterdir()):
        if p.is_file() and p.name != "EVENT_CONTEXT_SHA256_MANIFEST.json":
            hashes[p.name] = {"sha256": sha256_file(p), "size_bytes": p.stat().st_size}
    write_json(outdir / "EVENT_CONTEXT_SHA256_MANIFEST.json", hashes)

    print(json.dumps(status, indent=2, ensure_ascii=False))
    print(f"EVENT_CONTEXT_OUTPUT={outdir}")
    print("OTHER_EVENT_CONTEXT=PASS", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
