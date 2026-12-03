from __future__ import annotations

import json
import re
import shutil
from collections import defaultdict
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd

from ..core.baseline import load_config
from ..core.common import CASES
from .event_context import resolve_inputs


def _write_json(path: Path, data: Any) -> None:
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _bool(v: Any) -> bool:
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    return str(v).strip().lower() in {"true", "1", "yes", "y"}


def _within_cycle(values: np.ndarray | list[float], cycle_ps: float) -> np.ndarray:
    x = np.mod(np.asarray(values, dtype=float), float(cycle_ps))
    return np.where(np.isclose(x, cycle_ps, atol=1e-10), 0.0, x)


def _phase_name(within: np.ndarray, nmd_window_ps: float) -> np.ndarray:
    w = np.asarray(within, dtype=float)
    return np.where(w <= float(nmd_window_ps) + 1e-12, "RELAXATION_0_2", "RMSD_MTD_2_6")


def _window_name(within: np.ndarray, compression_window_ps: float, nmd_window_ps: float) -> np.ndarray:
    w = np.asarray(within, dtype=float)
    out = np.full(w.shape, "RMSD_MTD_2_6", dtype=object)
    out[w < float(compression_window_ps) - 1e-12] = "RELAX_0_1"
    out[(w >= float(compression_window_ps) - 1e-12) & (w <= float(nmd_window_ps) + 1e-12)] = "RELAX_1_2"
    return out


def _bin_start(within: np.ndarray, bin_ps: float, cycle_ps: float) -> np.ndarray:
    q = np.floor((np.asarray(within, dtype=float) + 1e-12) / float(bin_ps)).astype(int)
    q = np.clip(q, 0, int(round(float(cycle_ps) / float(bin_ps))) - 1)
    return q * float(bin_ps)


def _first_target_from_sequence(sequence: str, family: str) -> tuple[int | None, int | None]:
    target = {"CN5_FIRST": "CN5", "CN6_FIRST": "CN6", "CN7_FIRST": "CN7"}.get(str(family))
    if target is None:
        return None, None
    match = re.search(rf"(?:^|>){re.escape(target)}@(\d+)\[(\d+)\]", str(sequence))
    if match is None:
        return None, None
    return int(match.group(1)), int(match.group(2))


def _exposure_tables(
    engine: Path,
    package: Path,
    cycle_ps: float,
    nmd_window_ps: float,
    compression_window_ps: float,
    bin_ps: float,
) -> tuple[dict[float, float], dict[str, float], dict[str, float]]:
    config = load_config(package)
    threshold = float(config["kinetics"]["primary_threshold_layers"])
    paths = resolve_inputs(engine)
    exp_bin: dict[float, float] = defaultdict(float)
    exp_window: dict[str, float] = defaultdict(float)
    exp_phase: dict[str, float] = defaultdict(float)

    for surface, replicate in CASES:
        descriptor = paths["descriptor_dir"] / f"{surface}__{replicate}.h5"
        with h5py.File(descriptor, "r") as h:
            time_ps = np.asarray(h["time_ps"][:], dtype=float)
            depth = np.asarray(h["depth_layers"][:], dtype=float)
        if len(time_ps) < 2:
            raise ValueError(f"Insufficient time frames in {descriptor}")
        dt = float(np.nanmedian(np.diff(time_ps)))
        nsub = np.sum(np.isfinite(depth) & (depth >= threshold - 1e-12), axis=1)
        within = _within_cycle(time_ps, cycle_ps)
        bins = _bin_start(within, bin_ps, cycle_ps)
        windows = _window_name(within, compression_window_ps, nmd_window_ps)
        phases = _phase_name(within, nmd_window_ps)
        for key in np.unique(bins):
            exp_bin[float(key)] += float(np.sum(nsub[bins == key]) * dt)
        for key in np.unique(windows):
            exp_window[str(key)] += float(np.sum(nsub[windows == key]) * dt)
        for key in np.unique(phases):
            exp_phase[str(key)] += float(np.sum(nsub[phases == key]) * dt)
    return exp_bin, exp_window, exp_phase


def _add_times(
    category: str,
    times: np.ndarray,
    *,
    cycle_ps: float,
    nmd_window_ps: float,
    compression_window_ps: float,
    bin_ps: float,
    totals: dict[str, int],
    count_bin: dict[str, dict[float, int]],
    count_window: dict[str, dict[str, int]],
    count_phase: dict[str, dict[str, int]],
) -> None:
    x = np.asarray(times, dtype=float)
    x = x[np.isfinite(x)]
    if not len(x):
        return
    within = _within_cycle(x, cycle_ps)
    bins = _bin_start(within, bin_ps, cycle_ps)
    windows = _window_name(within, compression_window_ps, nmd_window_ps)
    phases = _phase_name(within, nmd_window_ps)
    totals[category] = totals.get(category, 0) + int(len(x))
    for value, n in zip(*np.unique(bins, return_counts=True)):
        count_bin[category][float(value)] += int(n)
    for value, n in zip(*np.unique(windows, return_counts=True)):
        count_window[category][str(value)] += int(n)
    for value, n in zip(*np.unique(phases, return_counts=True)):
        count_phase[category][str(value)] += int(n)


def _within_cycle_audit_pass(invariants: dict[str, Any]) -> bool:
    """Validate the within-cycle release contract.

    ``raw_md_rerun`` is provenance and is expected to be False.  It must be
    checked explicitly rather than included in ``all(invariants.values())``.
    """
    return bool(
        invariants.get("cases_30") is True
        and invariants.get("phase_audit_pass") is True
        and invariants.get("eligible_clear_otp_reconstructed") is True
        and invariants.get("otp_gateway_parse_failures_zero") is True
        and invariants.get("no_mechanism_recomputation") is True
        and invariants.get("raw_md_rerun") is False
    )


def run_gsnmd_within_cycle_audit(
    engine_root: Path,
    package_root: Path,
    outdir: Path | None = None,
    overwrite: bool = True,
    bin_ps: float = 0.25,
) -> dict[str, Any]:
    engine = Path(engine_root).resolve()
    package = Path(package_root).resolve()
    out = Path(outdir).resolve() if outdir is not None else engine / "gsnmd_within_cycle_audit"
    if out.exists():
        if overwrite:
            shutil.rmtree(out)
        elif any(out.iterdir()):
            raise FileExistsError(out)
    out.mkdir(parents=True, exist_ok=True)

    phase_root = engine / "gsnmd_phase_audit"
    phase_status_path = phase_root / "GSNMD_PHASE_AUDIT_STATUS.json"
    if not phase_status_path.is_file():
        raise FileNotFoundError("GS-NMD phase audit must run first")
    phase_status = json.loads(phase_status_path.read_text(encoding="utf-8"))
    if not phase_status.get("pass", False):
        raise RuntimeError("GS-NMD phase audit did not pass")
    policy = dict(phase_status["policy"])
    cycle_ps = float(policy.get("cycle_ps", 6.0))
    nmd_window_ps = float(policy.get("nmd_window_ps", 2.0))
    compression_window_ps = float(policy.get("compression_window_ps", 1.0))

    exp_bin, exp_window, exp_phase = _exposure_tables(
        engine,
        package,
        cycle_ps,
        nmd_window_ps,
        compression_window_ps,
        float(bin_ps),
    )

    nonotp = pd.read_csv(phase_root / "NON_OTP_RELAXATION_PERSISTENCE.csv.gz", low_memory=False)
    cn7 = pd.read_csv(phase_root / "CN7_RELAXATION_PERSISTENCE.csv.gz", low_memory=False)
    motion = pd.read_csv(phase_root / "MOTION_GSNMD_PHASE_CONTEXT.csv.gz", low_memory=False)

    totals: dict[str, int] = {}
    count_bin: dict[str, dict[float, int]] = defaultdict(lambda: defaultdict(int))
    count_window: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    count_phase: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))

    add = lambda name, vals: _add_times(
        name, vals,
        cycle_ps=cycle_ps,
        nmd_window_ps=nmd_window_ps,
        compression_window_ps=compression_window_ps,
        bin_ps=float(bin_ps),
        totals=totals,
        count_bin=count_bin,
        count_window=count_window,
        count_phase=count_phase,
    )

    add("NON_OTP_ALL", nonotp["start_time_ps"].to_numpy())
    subtype = nonotp["dominant_non_otp_subtype"].astype(str)
    add("NON_OTP_DISTORTED_TP_LIKE", nonotp.loc[subtype.str.startswith("TP_LIKE_Q4"), "start_time_ps"].to_numpy())
    add("NON_OTP_O_TP_INTERMEDIATE", nonotp.loc[subtype == "Q4_INTERMEDIATE_BAND", "start_time_ps"].to_numpy())
    add("CN7_SUBSURFACE_ALL", cn7["start_time_ps"].to_numpy())

    motion_sub = motion[motion["subsurface_motion_episode"].map(_bool)].copy()
    add("SUBSURFACE_SIGNIFICANT_MOTION", motion_sub["start_time_ps"].to_numpy())
    covered = motion_sub["overlaps_any_gap_qualified_stable_pair_path"].map(_bool)
    add("SUBSURFACE_MOTION_COVERED", motion_sub.loc[covered, "start_time_ps"].to_numpy())
    add("SUBSURFACE_MOTION_UNCOVERED", motion_sub.loc[~covered, "start_time_ps"].to_numpy())

    paths = resolve_inputs(engine)
    mechanism = engine / "mechanism"
    event_detail: list[dict[str, Any]] = []
    eligible_clear = 0
    parse_failures: list[dict[str, Any]] = []

    for surface, replicate in CASES:
        pairfile = mechanism / "partitions" / f"{surface}__{replicate}__stable_pairs_mechanism.csv.gz"
        descriptor = paths["descriptor_dir"] / f"{surface}__{replicate}.h5"
        with h5py.File(descriptor, "r") as h:
            time_ps = np.asarray(h["time_ps"][:], dtype=float)
        pairs = pd.read_csv(pairfile, low_memory=False)
        for _, row in pairs.iterrows():
            if not _bool(row.get("event_exists_independent_of_gateway", False)):
                continue
            if not _bool(row.get("subsurface_event", False)):
                continue
            source = str(row.get("source_state", ""))
            destination = str(row.get("destination_state", ""))
            if (source, destination) not in {("O", "TP"), ("TP", "O")}:
                continue
            family = str(row.get("geometric_gateway_family", ""))
            if family not in {"CN5_FIRST", "CN6_FIRST", "CN7_FIRST"}:
                continue
            eligible_clear += 1
            parsed = _first_target_from_sequence(str(row.get("geometric_cn_sequence", "")), family)
            if parsed == (None, None):
                parse_failures.append({
                    "pair_id": str(row.get("pair_id", "")),
                    "surface": surface,
                    "replicate": replicate,
                    "gateway_family": family,
                    "geometric_cn_sequence": str(row.get("geometric_cn_sequence", "")),
                })
                continue
            offset, run_frames = parsed
            path_start = int(row["gateway_path_start_frame"])
            gateway_start = path_start + int(offset)
            gateway_end = gateway_start + int(run_frames) - 1
            if not (0 <= gateway_start < len(time_ps)):
                parse_failures.append({
                    "pair_id": str(row.get("pair_id", "")),
                    "surface": surface,
                    "replicate": replicate,
                    "gateway_family": family,
                    "problem": "gateway_start_out_of_range",
                })
                continue
            time = float(time_ps[gateway_start])
            within = float(_within_cycle([time], cycle_ps)[0])
            onset_phase = str(_phase_name(np.asarray([within]), nmd_window_ps)[0])
            onset_window = str(_window_name(np.asarray([within]), compression_window_ps, nmd_window_ps)[0])
            event_detail.append({
                "pair_id": str(row.get("pair_id", "")),
                "surface": surface,
                "replicate": replicate,
                "carbon_local_index": int(row["carbon_local_index"]),
                "source_state": source,
                "destination_state": destination,
                "direction": f"{source}->{destination}",
                "gateway_family": family,
                "identity_family": str(row.get("identity_family", "")),
                "gateway_start_frame": gateway_start,
                "gateway_end_frame": gateway_end,
                "gateway_start_time_ps": time,
                "within_cycle_ps": within,
                "onset_window": onset_window,
                "onset_phase": onset_phase,
            })

    edf = pd.DataFrame(event_detail)
    edf.to_csv(out / "OTP_GATEWAY_WITHIN_CYCLE_ONSETS.csv.gz", index=False, compression="gzip")
    pd.DataFrame(parse_failures).to_csv(out / "OTP_GATEWAY_ONSET_PARSE_FAILURES.csv", index=False)

    categories: dict[str, pd.DataFrame] = {}
    if len(edf):
        categories = {
            "OTP_CLEAR_GATEWAY": edf,
            "O_TO_TP_CLEAR_GATEWAY": edf[edf["direction"] == "O->TP"],
            "TP_TO_O_CLEAR_GATEWAY": edf[edf["direction"] == "TP->O"],
            "OTP_CN5": edf[edf["gateway_family"] == "CN5_FIRST"],
            "OTP_CN6_SAME_CORE": edf[(edf["gateway_family"] == "CN6_FIRST") & (edf["identity_family"] == "SAME_CORE_REORIENTATION")],
            "OTP_CN6_FE_EXCHANGE": edf[(edf["gateway_family"] == "CN6_FIRST") & (edf["identity_family"] == "FE_EXCHANGE")],
            "OTP_CN7_PREEXISTING": edf[(edf["gateway_family"] == "CN7_FIRST") & (edf["identity_family"] == "PREEXISTING_SOURCE_TOP7_NEIGHBOR")],
            "OTP_CN7_TRUE_ADDITION": edf[(edf["gateway_family"] == "CN7_FIRST") & (edf["identity_family"] == "FE_ADDITION")],
        }
        for name, q in categories.items():
            add(name, q["gateway_start_time_ps"].to_numpy())

    # 0.25-ps histogram for all categories.
    hist_rows: list[dict[str, Any]] = []
    for category in sorted(totals):
        for start in np.arange(0.0, cycle_ps, float(bin_ps)):
            key = round(float(start), 10)
            n = int(count_bin[category].get(key, 0))
            exposure = float(exp_bin.get(key, 0.0))
            hist_rows.append({
                "category": category,
                "bin_start_ps": key,
                "bin_end_ps": key + float(bin_ps),
                "onset_count": n,
                "fraction_of_category": n / totals[category] if totals[category] else np.nan,
                "subsurface_C_exposure_ps": exposure,
                "onsets_per_1000_subsurface_C_ps": 1000.0 * n / exposure if exposure > 0 else np.nan,
            })
    hist = pd.DataFrame(hist_rows)
    hist.to_csv(out / "WITHIN_CYCLE_ONSET_HISTOGRAM_0p25ps.csv", index=False)

    window_rows: list[dict[str, Any]] = []
    for category in sorted(totals):
        for window in ["RELAX_0_1", "RELAX_1_2", "RMSD_MTD_2_6"]:
            n = int(count_window[category].get(window, 0))
            exposure = float(exp_window.get(window, 0.0))
            window_rows.append({
                "category": category,
                "window": window,
                "onset_count": n,
                "fraction_of_category": n / totals[category] if totals[category] else np.nan,
                "subsurface_C_exposure_ps": exposure,
                "onsets_per_1000_subsurface_C_ps": 1000.0 * n / exposure if exposure > 0 else np.nan,
            })
    pd.DataFrame(window_rows).to_csv(out / "WITHIN_CYCLE_WINDOW_RATE_SUMMARY.csv", index=False)

    phase_rows: list[dict[str, Any]] = []
    for category in sorted(totals):
        phase_rates: dict[str, float] = {}
        for phase in ["RELAXATION_0_2", "RMSD_MTD_2_6"]:
            n = int(count_phase[category].get(phase, 0))
            exposure = float(exp_phase.get(phase, 0.0))
            rate = 1000.0 * n / exposure if exposure > 0 else np.nan
            phase_rates[phase] = rate
            phase_rows.append({
                "category": category,
                "phase": phase,
                "onset_count": n,
                "fraction_of_category": n / totals[category] if totals[category] else np.nan,
                "subsurface_C_exposure_ps": exposure,
                "onsets_per_1000_subsurface_C_ps": rate,
            })
        ratio = phase_rates.get("RELAXATION_0_2", np.nan) / phase_rates.get("RMSD_MTD_2_6", np.nan) if phase_rates.get("RMSD_MTD_2_6", 0) > 0 else np.nan
        phase_rows.append({
            "category": category,
            "phase": "RELAXATION_TO_RMSD_RATE_RATIO",
            "onset_count": int(totals[category]),
            "fraction_of_category": np.nan,
            "subsurface_C_exposure_ps": np.nan,
            "onsets_per_1000_subsurface_C_ps": ratio,
        })
    phase_df = pd.DataFrame(phase_rows)
    phase_df.to_csv(out / "WITHIN_CYCLE_PHASE_RATE_SUMMARY.csv", index=False)

    otp_phase = phase_df[phase_df["category"].str.startswith("OTP_")].copy() if len(phase_df) else pd.DataFrame()
    otp_phase.to_csv(out / "OTP_GATEWAY_PHASE_RATE_SUMMARY.csv", index=False)

    invariants = {
        "cases_30": len(CASES) == 30,
        "phase_audit_pass": bool(phase_status.get("pass", False)),
        "eligible_clear_otp_reconstructed": int(len(edf)) == int(eligible_clear),
        "otp_gateway_parse_failures_zero": len(parse_failures) == 0,
        "no_mechanism_recomputation": True,
        "raw_md_rerun": False,
    }
    status = {
        "schema_version": 3,
        "cases_processed": len(CASES),
        "cycle_ps": cycle_ps,
        "nmd_window_ps": nmd_window_ps,
        "compression_window_ps": compression_window_ps,
        "bin_ps": float(bin_ps),
        "normalization": "onsets per 1000 subsurface-carbon protocol-ps",
        "protocol_source": "user-confirmed uniform production protocol; original production input files not retained; raw XYZ retained",
        "publication_terminology": {
            "internal_OTHER": "non-O/TP Fe-C coordination environments",
            "major_subtypes": [
                "distorted TP-like Fe-C coordination",
                "O-TP intermediate Fe-C coordination",
                "other non-ideal Fe-C coordination environments",
            ],
        },
        "eligible_clear_otp_gateways": int(eligible_clear),
        "successfully_reconstructed_otp_gateways": int(len(edf)),
        "counts": {key: int(value) for key, value in sorted(totals.items())},
        "invariants": invariants,
        "interpretation_policy": [
            "A relaxation/RMSD onset-rate ratio greater than one indicates enrichment in the nominal/effective relaxation window after exposure normalization; it does not prove an unbiased transition.",
            "A ratio below one indicates enrichment during active RMSD-MTD sampling; it does not by itself imply an unphysical artefact.",
            "Shell geometry and Fe identity remain independent when interpreting CN7 phase dependence.",
        ],
    }
    status["pass"] = _within_cycle_audit_pass(invariants)
    _write_json(out / "WITHIN_CYCLE_AUDIT_STATUS.json", status)
    return status
