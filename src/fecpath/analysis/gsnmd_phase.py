from __future__ import annotations

import argparse
import json
import shutil
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd

from ..core.baseline import load_config
from ..core.common import CASES
from ..core.geometry import rank_gap_state
from ..core.topology import LABEL_O, LABEL_TP, LABEL_OTHER, LABEL_UNRESOLVED
from .event_context import other_reason_labels, resolve_inputs


FRAME_PUBLIC = {
    int(LABEL_O): "O",
    int(LABEL_TP): "TP",
    int(LABEL_OTHER): "NON_O_TP",
    int(LABEL_UNRESOLVED): "UNRESOLVED",
}
FRAME_INTERNAL = {
    int(LABEL_O): "O",
    int(LABEL_TP): "TP",
    int(LABEL_OTHER): "OTHER",
    int(LABEL_UNRESOLVED): "UNRESOLVED",
}
RELAX_PHASES = {"NMD_COMPRESSION", "NMD_RELEASE"}


def _write_json(path: Path, data: Any) -> None:
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _bool(v: Any) -> bool:
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    return str(v).strip().lower() in {"true", "1", "yes", "y"}


def _policy_from_config(config: dict[str, Any]) -> dict[str, Any]:
    raw = dict(config.get("gsnmd_phase", {}))
    return {
        "cycle_ps": float(raw.get("cycle_ps", 6.0)),
        "nmd_window_ps": float(raw.get("nmd_window_ps", 2.0)),
        "compression_window_ps": float(raw.get("compression_window_ps", 1.0)),
        "cycle_offset_ps": float(raw.get("cycle_offset_ps", 0.0)),
        "post_capture_nmd_role": str(raw.get(
            "post_capture_nmd_role",
            "EFFECTIVE_RELAXATION_FOR_SUBSURFACE_CARBON",
        )),
        "rmsd_role": str(raw.get("rmsd_role", "ACTIVE_RMSD_MTD_EXPLORATION")),
        "scheduler_semantics": str(raw.get(
            "scheduler_semantics",
            "NMD_COMPRESSION_then_NMD_RELEASE_then_RMSD_MTD_ACTIVE",
        )),
        "publication_note": str(raw.get(
            "publication_note",
            "protocol time is biased GS-NMD time, not an unbiased physical clock",
        )),
    }


def _validate_policy(p: dict[str, Any]) -> None:
    cycle = float(p["cycle_ps"])
    nmd = float(p["nmd_window_ps"])
    comp = float(p["compression_window_ps"])
    if not (cycle > 0 and 0 < nmd < cycle and 0 < comp < nmd):
        raise ValueError(f"Invalid GS-NMD phase policy: {p}")


def scheduler_phase(time_ps: np.ndarray, policy: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return scheduler phase, cycle id and within-cycle time for sampled frames.

    Matches the supplied Andersen/GS-NMD implementation:
      nmd=True while nmd_time/md_time + floor(t/md_time) - t/md_time >= 0.
    For the user-confirmed production schedule this is 2 ps NMD inside a 6 ps cycle.
    The NMD sub-cycle is 1 ps compressed boundary then 1 ps released boundary.
    """
    t = np.asarray(time_ps, dtype=float)
    cycle = float(policy["cycle_ps"])
    nmd = float(policy["nmd_window_ps"])
    comp = float(policy["compression_window_ps"])
    offset = float(policy.get("cycle_offset_ps", 0.0))
    shifted = t - offset
    cycle_id = np.floor(shifted / cycle + 1e-12).astype(np.int64)
    within = shifted - cycle_id * cycle
    # Fold tiny floating-point boundary excursions back into [0, cycle).
    within = np.where(within < -1e-9, np.mod(shifted, cycle), within)
    within = np.where(within >= cycle - 1e-9, 0.0, within)
    phase = np.full(t.shape, "RMSD_MTD_ACTIVE", dtype=object)
    phase[within < comp - 1e-12] = "NMD_COMPRESSION"
    phase[(within >= comp - 1e-12) & (within <= nmd + 1e-12)] = "NMD_RELEASE"
    return phase, cycle_id, within


def _interval_context(
    phase: np.ndarray,
    cycle_id: np.ndarray,
    time_ps: np.ndarray,
    start: int,
    end: int,
    cycle_ps: float = 6.0,
) -> dict[str, Any]:
    if len(phase) == 0:
        return {}
    start = max(0, int(start))
    end = min(len(phase) - 1, int(end))
    if end < start:
        return {
            "start_frame": start,
            "end_frame": end,
            "phase_class": "NO_INTERVAL",
            "rmsd_frame_fraction": 0.0,
            "relaxation_frame_fraction": 0.0,
            "persists_rmsd_to_relaxation": False,
            "persists_relaxation_to_rmsd": False,
            "multi_cycle_persistent": False,
        }
    ph = np.asarray(phase[start:end + 1], dtype=object)
    cy = np.asarray(cycle_id[start:end + 1], dtype=np.int64)
    rmsd = ph == "RMSD_MTD_ACTIVE"
    relax = np.isin(ph, list(RELAX_PHASES))
    rmsd_idx = np.flatnonzero(rmsd)
    relax_idx = np.flatnonzero(relax)
    rmsd_to_relax = bool(len(rmsd_idx) and len(relax_idx) and np.any(relax_idx[:, None] > rmsd_idx[None, :]))
    relax_to_rmsd = bool(len(rmsd_idx) and len(relax_idx) and np.any(rmsd_idx[:, None] > relax_idx[None, :]))
    if np.all(rmsd):
        cls = "RMSD_ONLY"
    elif np.all(relax):
        cls = "RELAXATION_ONLY"
    elif ph[0] == "RMSD_MTD_ACTIVE" and rmsd_to_relax:
        cls = "RMSD_INITIATED_RELAXATION_PERSISTENT"
    elif ph[0] in RELAX_PHASES and relax_to_rmsd:
        cls = "RELAXATION_TO_RMSD_SPANNING"
    else:
        cls = "MULTIPHASE_SPANNING"
    duration = float(time_ps[end] - time_ps[start]) if end > start else 0.0
    return {
        "start_frame": start,
        "end_frame": end,
        "start_time_ps": float(time_ps[start]),
        "end_time_ps": float(time_ps[end]),
        "duration_sampled_ps": duration,
        "start_scheduler_phase": str(ph[0]),
        "end_scheduler_phase": str(ph[-1]),
        "phase_class": cls,
        "rmsd_frame_fraction": float(np.mean(rmsd)),
        "relaxation_frame_fraction": float(np.mean(relax)),
        "contains_rmsd": bool(np.any(rmsd)),
        "contains_relaxation": bool(np.any(relax)),
        "persists_rmsd_to_relaxation": rmsd_to_relax,
        "persists_relaxation_to_rmsd": relax_to_rmsd,
        "cycle_count_sampled": int(len(np.unique(cy))),
        "multi_cycle_persistent": bool(duration >= float(cycle_ps) - 1e-9),
    }


def _segments(mask: np.ndarray) -> list[tuple[int, int]]:
    a = np.asarray(mask, dtype=bool)
    out: list[tuple[int, int]] = []
    i = 0
    while i < len(a):
        if not a[i]:
            i += 1
            continue
        j = i + 1
        while j < len(a) and a[j]:
            j += 1
        out.append((i, j - 1))
        i = j
    return out


def _mode(values: list[str], default: str = "NONE") -> tuple[str, float]:
    vals = [str(v) for v in values if str(v) not in {"", "nan", "None"}]
    if not vals:
        return default, 0.0
    key, count = Counter(vals).most_common(1)[0]
    return key, float(count / len(vals))


def _gateway_cn(family: str) -> int | None:
    return {"CN5_FIRST": 5, "CN6_FIRST": 6, "CN7_FIRST": 7}.get(str(family))


def _first_run_in_interval(shell: np.ndarray, target: int, start: int, end: int) -> tuple[int | None, int | None]:
    start = max(0, int(start)); end = min(len(shell) - 1, int(end))
    if end < start:
        return None, None
    idx = np.flatnonzero(np.asarray(shell[start:end + 1]) == int(target))
    if not len(idx):
        return None, None
    s_local = int(idx[0])
    e_local = s_local
    while e_local + 1 <= end - start and int(shell[start + e_local + 1]) == int(target):
        e_local += 1
    return start + s_local, start + e_local


def _summarize_phase_rows(df: pd.DataFrame, keys: list[str], count_name: str) -> pd.DataFrame:
    if df.empty:
        return pd.DataFrame(columns=keys + ["phase_class", count_name, "fraction_within_group"])
    grouped = df.groupby(keys + ["phase_class"], dropna=False, as_index=False).size().rename(columns={"size": count_name})
    grouped["fraction_within_group"] = grouped[count_name] / grouped.groupby(keys, dropna=False)[count_name].transform("sum")
    return grouped


def run_gsnmd_phase_audit(
    output_root: Path,
    package_root: Path,
    outdir: Path | None = None,
    overwrite: bool = True,
    policy_override: dict[str, Any] | None = None,
) -> dict[str, Any]:
    engine = Path(output_root).resolve()
    package = Path(package_root).resolve()
    out = Path(outdir).resolve() if outdir is not None else engine / "gsnmd_phase_audit"
    if out.exists():
        if overwrite:
            shutil.rmtree(out)
        elif any(out.iterdir()):
            raise FileExistsError(out)
    out.mkdir(parents=True, exist_ok=True)

    config = load_config(package)
    policy = _policy_from_config(config)
    if policy_override:
        policy.update(policy_override)
    _validate_policy(policy)
    policy.update({
        "publication_state_name_for_internal_OTHER": "NON_O_TP",
        "internal_state_label_retained_for_regression": "OTHER",
        "analysis_scope": "subsurface post-capture structural/event context; no MD rerun",
    })
    _write_json(out / "GSNMD_PHASE_POLICY.json", policy)
    _write_json(out / "GSNMD_PRODUCTION_PROTOCOL_PROVENANCE.json", {
        "provenance_type": "USER_CONFIRMED_UNIFORM_PRODUCTION_PROTOCOL",
        "original_production_input_files_retained": False,
        "raw_xyz_retained": True,
        "statement": "All 30 production trajectories used the same GS-NMD input protocol as the supplied representative input.",
        "scheduler": {
            "cycle_ps": float(policy["cycle_ps"]),
            "nmd_window_ps": float(policy["nmd_window_ps"]),
            "compression_window_ps": float(policy["compression_window_ps"]),
            "rmsd_mtd_active_window_ps": [float(policy["nmd_window_ps"]), float(policy["cycle_ps"])],
        },
        "interpretation": "For already captured subsurface carbon remaining below the active pulse boundary, the NMD interval is treated as a nominal/effective relaxation window. This does not imply globally unbiased dynamics.",
    })

    manifest = json.loads((engine / "RUN_MANIFEST.json").read_text(encoding="utf-8"))
    calibration = manifest.get("calibration")
    if not isinstance(calibration, dict):
        raise KeyError("RUN_MANIFEST.json missing calibration")
    paths = resolve_inputs(engine)
    mechanism = engine / "mechanism"
    depth_threshold = float(config["kinetics"]["primary_threshold_layers"])

    dc_runs: list[dict[str, Any]] = []
    cn7_runs: list[dict[str, Any]] = []
    event_rows: list[dict[str, Any]] = []
    motion_rows: list[dict[str, Any]] = []
    case_rows: list[dict[str, Any]] = []

    for case_idx, (surface, replicate) in enumerate(CASES, start=1):
        print(f"[GSNMD-PHASE] case {case_idx:02d}/30 {surface} {replicate}", flush=True)
        descriptor = paths["descriptor_dir"] / f"{surface}__{replicate}.h5"
        sidecar = paths["sidecar_dir"] / f"{surface}__{replicate}__core_topology.h5"
        endpoint = paths["endpoint_graph_dir"] / f"{surface}__{replicate}__endpoint_graph.h5"
        pair_file = mechanism / "partitions" / f"{surface}__{replicate}__stable_pairs_mechanism.csv.gz"
        motion_file = mechanism / "partitions" / f"{surface}__{replicate}__motion_mechanism.csv.gz"
        missing = [str(p) for p in (descriptor, sidecar, endpoint, pair_file, motion_file) if not p.is_file()]
        if missing:
            raise FileNotFoundError(f"Missing GS-NMD phase-audit inputs for {surface} {replicate}: {missing}")

        with h5py.File(descriptor, "r") as hd, h5py.File(sidecar, "r") as hs, h5py.File(endpoint, "r") as he:
            time_ps = np.asarray(hd["time_ps"][:], dtype=float)
            depth = np.asarray(hd["depth_layers"][:], dtype=np.float32)
            frame_class = np.asarray(hs["endpoint_frame_class"][:], dtype=np.int8)
            shell_cn = np.asarray(hs["shell_candidate_cn"][:], dtype=np.int8)
            q4 = np.asarray(hs["q4_selected_six_core"][:], dtype=np.float32)
            o_rms = np.asarray(hs["o_template_rms"][:], dtype=np.float32)
            tp_rms = np.asarray(hs["tp_template_rms"][:], dtype=np.float32)
            stable = np.asarray(he["stable_endpoint_state_with_other"][:], dtype=np.int8)

        phase, cycle_id, within = scheduler_phase(time_ps, policy)
        subsurface = np.isfinite(depth) & (depth >= depth_threshold - 1e-12)
        reasons = other_reason_labels(frame_class, q4, o_rms, tp_rms, calibration)
        dt = float(np.nanmedian(np.diff(time_ps))) if len(time_ps) > 1 else 0.01

        # Resolved non-O/TP residence-stable runs (internal state OTHER).
        case_dc = 0
        case_dc_relax = 0
        for carbon in range(stable.shape[1]):
            for start, end in _segments(stable[:, carbon] == int(LABEL_OTHER)):
                dep = np.asarray(depth[start:end + 1, carbon], dtype=float)
                dep_med = float(np.nanmedian(dep)) if np.any(np.isfinite(dep)) else np.nan
                if not np.isfinite(dep_med) or dep_med < depth_threshold - 1e-12:
                    continue
                ctx = _interval_context(phase, cycle_id, time_ps, start, end, float(policy["cycle_ps"]))
                dom_reason, reason_fraction = _mode(reasons[start:end + 1, carbon].tolist(), "NO_REASON")
                row = {
                    "surface": surface,
                    "replicate": replicate,
                    "carbon_local_index": carbon,
                    "internal_state": "OTHER",
                    "publication_state": "NON_O_TP",
                    "dominant_non_otp_subtype": dom_reason,
                    "dominant_subtype_fraction": reason_fraction,
                    "depth_median_layers": dep_med,
                    "residence_ps": float((end - start + 1) * dt),
                    **ctx,
                }
                dc_runs.append(row)
                case_dc += 1
                case_dc_relax += int(bool(ctx.get("contains_relaxation", False)))

        # Subsurface CN7 runs, retaining the local-core state independently.
        case_cn7 = 0
        case_cn7_rmsd_relax = 0
        for carbon in range(shell_cn.shape[1]):
            for start, end in _segments(shell_cn[:, carbon] == 7):
                sub = np.asarray(subsurface[start:end + 1, carbon], dtype=bool)
                if not np.any(sub):
                    continue
                # Require median depth to be subsurface so surface-touching flashes do not dominate.
                dep = np.asarray(depth[start:end + 1, carbon], dtype=float)
                dep_med = float(np.nanmedian(dep)) if np.any(np.isfinite(dep)) else np.nan
                if not np.isfinite(dep_med) or dep_med < depth_threshold - 1e-12:
                    continue
                ctx = _interval_context(phase, cycle_id, time_ps, start, end, float(policy["cycle_ps"]))
                states = [FRAME_PUBLIC.get(int(v), f"STATE_{int(v)}") for v in frame_class[start:end + 1, carbon]]
                dom_state, state_fraction = _mode(states, "UNKNOWN")
                row = {
                    "surface": surface,
                    "replicate": replicate,
                    "carbon_local_index": carbon,
                    "shell_candidate": "CN7",
                    "dominant_local_geometry": dom_state,
                    "dominant_geometry_fraction": state_fraction,
                    "depth_median_layers": dep_med,
                    "run_ps": float((end - start + 1) * dt),
                    **ctx,
                }
                cn7_runs.append(row)
                case_cn7 += 1
                case_cn7_rmsd_relax += int(bool(ctx.get("persists_rmsd_to_relaxation", False)))

        pairs = pd.read_csv(pair_file, low_memory=False)
        for _, r in pairs.iterrows():
            if not _bool(r.get("event_exists_independent_of_gateway", False)):
                continue
            carbon = int(r["carbon_local_index"])
            ps = int(r.get("gateway_path_start_frame", int(r["source_end_frame"]) + 1))
            pe = int(r.get("gateway_path_end_frame", int(r["destination_start_frame"]) - 1))
            fam = str(r.get("geometric_gateway_family", "NO_CLEAR"))
            target_cn = _gateway_cn(fam)
            gs, ge = (None, None)
            if target_cn is not None and pe >= ps:
                gs, ge = _first_run_in_interval(shell_cn[:, carbon], target_cn, ps, pe)
            if gs is None:
                # Fall back to the whole inter-endpoint path for phase context.
                gs, ge = ps, pe
                interval_kind = "PATH_INTERVAL_FALLBACK"
            else:
                interval_kind = "PRIMARY_GATEWAY_RUN"
            gateway_ctx = _interval_context(phase, cycle_id, time_ps, gs, ge, float(policy["cycle_ps"])) if ge >= gs else {
                "phase_class": "NO_PATH_FRAMES",
                "contains_relaxation": False,
                "contains_rmsd": False,
                "persists_rmsd_to_relaxation": False,
                "relaxation_frame_fraction": 0.0,
                "rmsd_frame_fraction": 0.0,
                "multi_cycle_persistent": False,
            }
            ds = int(r["destination_start_frame"]); de = int(r["destination_end_frame"])
            dest_ctx = _interval_context(phase, cycle_id, time_ps, ds, de, float(policy["cycle_ps"]))
            event_rows.append({
                "pair_id": str(r.get("pair_id", "")),
                "surface": surface,
                "replicate": replicate,
                "carbon_local_index": carbon,
                "state_pair_internal": str(r.get("state_pair", "")),
                "state_pair_public": str(r.get("state_pair", "")).replace("OTHER", "NON_O_TP"),
                "geometric_gateway_family": fam,
                "identity_family": str(r.get("identity_family", "")),
                "subsurface_event": _bool(r.get("subsurface_event", False)),
                "primary_pair_quality": _bool(r.get("primary_pair_quality", False)),
                "gateway_interval_kind": interval_kind,
                "gateway_phase_class": gateway_ctx.get("phase_class", "NO_INTERVAL"),
                "gateway_rmsd_frame_fraction": gateway_ctx.get("rmsd_frame_fraction", 0.0),
                "gateway_relaxation_frame_fraction": gateway_ctx.get("relaxation_frame_fraction", 0.0),
                "gateway_persists_rmsd_to_relaxation": gateway_ctx.get("persists_rmsd_to_relaxation", False),
                "gateway_multi_cycle_persistent": gateway_ctx.get("multi_cycle_persistent", False),
                "destination_phase_class": dest_ctx.get("phase_class", "NO_INTERVAL"),
                "destination_relaxation_frame_fraction": dest_ctx.get("relaxation_frame_fraction", 0.0),
                "destination_observed_in_relaxation": dest_ctx.get("contains_relaxation", False),
                "destination_spans_multiple_cycles": dest_ctx.get("multi_cycle_persistent", False),
            })

        motions = pd.read_csv(motion_file, low_memory=False)
        for _, r in motions.iterrows():
            start = int(r["start_frame"]); end = int(r["end_frame"])
            ctx = _interval_context(phase, cycle_id, time_ps, start, end, float(policy["cycle_ps"]))
            motion_rows.append({
                "motion_episode_id": str(r.get("motion_episode_id", "")),
                "surface": surface,
                "replicate": replicate,
                "carbon_local_index": int(r["carbon_local_index"]),
                "subsurface_motion_episode": _bool(r.get("subsurface_motion_episode", False)),
                "overlaps_any_gap_qualified_stable_pair_path": _bool(r.get("overlaps_any_gap_qualified_stable_pair_path", False)),
                "anchor_pair_internal": str(r.get("anchor_pair", "")),
                "anchor_pair_public": str(r.get("anchor_pair", "")).replace("OTHER", "NON_O_TP"),
                **ctx,
            })

        case_rows.append({
            "surface": surface,
            "replicate": replicate,
            "n_frames": int(len(time_ps)),
            "median_frame_dt_ps": dt,
            "duration_ps": float(time_ps[-1] - time_ps[0]) if len(time_ps) > 1 else 0.0,
            "nominal_relaxation_frame_fraction": float(np.mean(np.isin(phase, list(RELAX_PHASES)))),
            "nominal_rmsd_frame_fraction": float(np.mean(phase == "RMSD_MTD_ACTIVE")),
            "non_otp_stable_runs": case_dc,
            "non_otp_runs_observed_in_relaxation": case_dc_relax,
            "cn7_subsurface_runs": case_cn7,
            "cn7_rmsd_to_relaxation_runs": case_cn7_rmsd_relax,
        })

    dc = pd.DataFrame(dc_runs)
    cn7 = pd.DataFrame(cn7_runs)
    events = pd.DataFrame(event_rows)
    motion = pd.DataFrame(motion_rows)
    cases = pd.DataFrame(case_rows)

    dc.to_csv(out / "NON_OTP_RELAXATION_PERSISTENCE.csv.gz", index=False, compression="gzip")
    cn7.to_csv(out / "CN7_RELAXATION_PERSISTENCE.csv.gz", index=False, compression="gzip")
    events.to_csv(out / "EVENT_GSNMD_PHASE_CONTEXT.csv.gz", index=False, compression="gzip")
    motion.to_csv(out / "MOTION_GSNMD_PHASE_CONTEXT.csv.gz", index=False, compression="gzip")
    cases.to_csv(out / "GSNMD_PHASE_CASE_AUDIT.csv", index=False)

    dc_summary = _summarize_phase_rows(dc, ["surface", "dominant_non_otp_subtype"], "run_count")
    cn7_summary = _summarize_phase_rows(cn7, ["surface", "dominant_local_geometry"], "run_count")
    if not events.empty:
        ev = events.copy()
        ev["phase_class"] = ev["gateway_phase_class"]
        event_summary = _summarize_phase_rows(
            ev,
            ["surface", "state_pair_public", "geometric_gateway_family", "identity_family"],
            "event_count",
        )
    else:
        event_summary = pd.DataFrame()
    if not motion.empty:
        motion_summary = _summarize_phase_rows(
            motion,
            ["surface", "subsurface_motion_episode", "overlaps_any_gap_qualified_stable_pair_path"],
            "motion_count",
        )
    else:
        motion_summary = pd.DataFrame()

    dc_summary.to_csv(out / "NON_OTP_RELAXATION_SUMMARY.csv", index=False)
    cn7_summary.to_csv(out / "CN7_RELAXATION_SUMMARY.csv", index=False)
    event_summary.to_csv(out / "EVENT_GSNMD_PHASE_SUMMARY.csv", index=False)
    motion_summary.to_csv(out / "MOTION_GSNMD_PHASE_SUMMARY.csv", index=False)

    status = {
        "schema_version": 2,
        "cases_complete": int(len(cases)),
        "policy": policy,
        "terminology": {
            "publication_term": "non-O/TP Fe-C coordination environments",
            "machine_legacy_label": "OTHER",
            "rule": "machine label retained only for frozen regression/provenance; manuscript and figure-facing text should use non-O/TP Fe-C coordination environments and the validated descriptive subtypes",
        },
        "counts": {
            "non_otp_stable_runs": int(len(dc)),
            "cn7_subsurface_runs": int(len(cn7)),
            "event_exists_pairs": int(len(events)),
            "significant_motion_episodes": int(len(motion)),
        },
        "invariants": {
            "cases_30": len(cases) == 30,
            "phase_fractions_sum_one_by_case": bool(np.allclose(
                cases["nominal_relaxation_frame_fraction"] + cases["nominal_rmsd_frame_fraction"], 1.0, atol=1e-10
            )) if len(cases) else False,
            "internal_other_not_reclassified": True,
            "no_mechanism_recomputation": True,
        },
        "scientific_interpretation_policy": [
            "RMSD_ONLY means acceleration-accessed under the scheduler, not automatically unphysical.",
            "RMSD_INITIATED_RELAXATION_PERSISTENT is stronger evidence that an accessed configuration survives into the subsequent nominal relaxation window.",
            "RELAXATION_ONLY does not prove an unbiased barrier crossing; the preceding RMSD history may have prepared the local structure.",
            "Protocol-time phase fractions are not equilibrium probabilities or physical rate constants.",
        ],
    }
    status["pass"] = bool(all(status["invariants"].values()))
    _write_json(out / "GSNMD_PHASE_AUDIT_STATUS.json", status)
    return status


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="GS-NMD phase and relaxation-persistence audit")
    parser.add_argument("--output", required=True, type=Path, help="FeC-Path engine root (.engine)")
    parser.add_argument("--package", required=True, type=Path, help="FeC-Path package root")
    parser.add_argument("--outdir", type=Path)
    parser.add_argument("--policy", type=Path, help="optional JSON overrides for phase policy")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args(argv)
    override = json.loads(args.policy.read_text(encoding="utf-8")) if args.policy else None
    result = run_gsnmd_phase_audit(args.output, args.package, args.outdir, args.overwrite, override)
    print(json.dumps(result, indent=2, ensure_ascii=False))
    return 0 if result.get("pass") else 2


if __name__ == "__main__":
    raise SystemExit(main())
