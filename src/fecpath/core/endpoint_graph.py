from __future__ import annotations

import concurrent.futures as cf
import traceback
from collections import Counter
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd

from .topology import LABEL_O, LABEL_OTHER, LABEL_TP, LABEL_UNRESOLVED
from .common import CASES


def _bridge_short_unresolved(values: np.ndarray, maximum_gap: int) -> np.ndarray:
    out = np.asarray(values, dtype=np.int8).copy()
    if maximum_gap <= 0:
        return out
    index = 0
    while index < len(out):
        if out[index] != LABEL_UNRESOLVED:
            index += 1
            continue
        start = index
        while index < len(out) and out[index] == LABEL_UNRESOLVED:
            index += 1
        stop = index
        left = int(out[start - 1]) if start > 0 else 0
        right = int(out[stop]) if stop < len(out) else 0
        if stop - start <= maximum_gap and left in (LABEL_O, LABEL_TP, LABEL_OTHER) and left == right:
            out[start:stop] = left
    return out


def _fuzzy_medoid(cores: np.ndarray, minimum_shared: int = 5) -> tuple[tuple[int, ...], float, float]:
    valid = [tuple(sorted(set(map(int, row)))) for row in np.asarray(cores) if len(set(map(int, row))) == 6]
    if not valid:
        return tuple(), 0.0, 0.0
    unique = list(dict.fromkeys(valid))
    best = tuple()
    best_support = -1
    best_overlap = -1.0
    for candidate in unique:
        overlaps = np.asarray([len(set(candidate) & set(other)) for other in valid], dtype=float)
        support = int(np.count_nonzero(overlaps >= minimum_shared))
        mean_overlap = float(np.mean(overlaps))
        if support > best_support or (support == best_support and mean_overlap > best_overlap):
            best = candidate
            best_support = support
            best_overlap = mean_overlap
    exact = Counter(valid).most_common(1)[0][1] / len(valid)
    return best, float(best_support / len(valid)), float(exact)


def build_stable_endpoint_graph_arrays(
    frame_class: np.ndarray,
    selected_core_ids: np.ndarray,
    q4: np.ndarray,
    o_rms: np.ndarray,
    tp_rms: np.ndarray,
    time_ps: np.ndarray,
    calibration: dict[str, Any],
    config: dict,
) -> tuple[np.ndarray, pd.DataFrame]:
    dt = float(np.median(np.diff(time_ps))) if len(time_ps) > 1 else 0.01
    minimum_frames = max(
        1,
        int(round(float(config["endpoint_core"]["minimum_endpoint_residence_ps"]) / max(dt, 1e-12))),
    )
    bridge_frames = max(
        0,
        int(round(float(config["endpoint_core"]["maximum_hysteresis_gap_ps"]) / max(dt, 1e-12))),
    )
    support_min = float(config["endpoint_core"]["minimum_five_of_six_support_fraction"])
    stable = np.zeros_like(frame_class, dtype=np.int8)
    rows: list[dict[str, Any]] = []
    run_id = 0

    for carbon in range(frame_class.shape[1]):
        series = _bridge_short_unresolved(frame_class[:, carbon], bridge_frames)
        start = 0
        while start < len(series):
            state = int(series[start])
            stop = start + 1
            while stop < len(series) and int(series[stop]) == state:
                stop += 1
            length = stop - start
            if state != LABEL_UNRESOLVED and length >= minimum_frames:
                medoid, fuzzy, exact = _fuzzy_medoid(selected_core_ids[start:stop, carbon])
                q = np.asarray(q4[start:stop, carbon], dtype=float)
                oq = np.asarray(o_rms[start:stop, carbon], dtype=float)
                tq = np.asarray(tp_rms[start:stop, carbon], dtype=float)
                q_med = float(np.nanmedian(q)) if np.any(np.isfinite(q)) else np.nan
                o_med = float(np.nanmedian(oq)) if np.any(np.isfinite(oq)) else np.nan
                tp_med = float(np.nanmedian(tq)) if np.any(np.isfinite(tq)) else np.nan
                margin = abs(o_med - tp_med) if np.isfinite(o_med) and np.isfinite(tp_med) else np.nan

                run_label = LABEL_OTHER
                if (
                    state == LABEL_O
                    and q_med >= calibration["q4_o_candidate_min"] - 1e-12
                    and o_med <= calibration["o_template_rms_max"] + 1e-12
                    and o_med + calibration["minimum_template_margin"] <= tp_med + 1e-12
                ):
                    run_label = LABEL_O
                elif (
                    state == LABEL_TP
                    and q_med <= calibration["q4_tp_candidate_max"] + 1e-12
                    and tp_med <= calibration["tp_template_rms_max"] + 1e-12
                    and tp_med + calibration["minimum_template_margin"] <= o_med + 1e-12
                ):
                    run_label = LABEL_TP
                accepted = bool(len(medoid) == 6 and fuzzy + 1e-12 >= support_min)
                if accepted:
                    stable[start:stop, carbon] = run_label
                    accepted_id = run_id
                    run_id += 1
                else:
                    accepted_id = -1
                rows.append({
                    "run_id": accepted_id,
                    "carbon_local_index": carbon,
                    "start_frame": start,
                    "end_frame": stop - 1,
                    "frame_count": length,
                    "residence_ps": float(length * dt),
                    "frame_candidate_state": (
                        "O" if state == LABEL_O else
                        "TP" if state == LABEL_TP else
                        "OTHER_6C"
                    ),
                    "confirmed_endpoint_label": (
                        "O" if run_label == LABEL_O else
                        "TP" if run_label == LABEL_TP else
                        "OTHER_6C"
                    ),
                    "medoid_core_local_ids": ";".join(map(str, medoid)),
                    "five_of_six_support_fraction": fuzzy,
                    "exact_core_mode_fraction": exact,
                    "q4_median": q_med,
                    "q4_iqr": float(np.nanquantile(q, 0.75) - np.nanquantile(q, 0.25)) if np.any(np.isfinite(q)) else np.nan,
                    "o_template_rms_median": o_med,
                    "tp_template_rms_median": tp_med,
                    "template_margin_median": margin,
                    "accepted_stable_endpoint_run": accepted,
                })
            start = stop
    return stable, pd.DataFrame(rows)


def _worker(task: dict[str, Any]) -> dict[str, Any]:
    try:
        sidecar = Path(task["sidecar"])
        output_h5 = Path(task["output_h5"])
        output_csv = Path(task["output_csv"])
        calibration = task["calibration"]
        config = task["config"]
        with h5py.File(sidecar, "r") as source:
            time_ps = np.asarray(source["time_ps"][:], dtype=float)
            frame_class = np.asarray(source["endpoint_frame_class"][:], dtype=np.int8)
            core_ids = np.asarray(source["selected_core_fe_local_ids"][:], dtype=np.int32)
            q4 = np.asarray(source["q4_selected_six_core"][:], dtype=np.float32)
            o_rms = np.asarray(source["o_template_rms"][:], dtype=np.float32)
            tp_rms = np.asarray(source["tp_template_rms"][:], dtype=np.float32)
        stable, runs = build_stable_endpoint_graph_arrays(
            frame_class, core_ids, q4, o_rms, tp_rms, time_ps, calibration, config
        )
        output_h5.parent.mkdir(parents=True, exist_ok=True)
        with h5py.File(output_h5, "w") as target:
            target.attrs["complete"] = True
            target.attrs["schema_version"] = "stable_endpoint_graph_schema_1"
            target.attrs["surface"] = task["surface"]
            target.attrs["replicate"] = task["replicate"]
            target.create_dataset("time_ps", data=time_ps)
            stable_main = np.where(np.isin(stable, [LABEL_O, LABEL_TP]), stable, 0).astype(np.int8)
            target.create_dataset(
                "stable_endpoint_state", data=stable_main, dtype="i1",
                chunks=(min(32, stable.shape[0]), stable.shape[1]),
                compression="lzf", shuffle=True
            )
            target.create_dataset(
                "stable_endpoint_state_with_other", data=stable, dtype="i1",
                chunks=(min(32, stable.shape[0]), stable.shape[1]),
                compression="lzf", shuffle=True
            )
        runs.insert(0, "replicate", task["replicate"])
        runs.insert(0, "surface", task["surface"])
        runs.to_csv(output_csv, index=False, compression="gzip")
        return {
            "ok": True,
            "surface": task["surface"],
            "replicate": task["replicate"],
            "endpoint_graph": str(output_h5.resolve()),
            "run_table": str(output_csv.resolve()),
            "accepted_runs": int(runs.accepted_stable_endpoint_run.sum()) if len(runs) else 0,
            "O_runs": int(((runs.confirmed_endpoint_label == "O") & runs.accepted_stable_endpoint_run).sum()) if len(runs) else 0,
            "TP_runs": int(((runs.confirmed_endpoint_label == "TP") & runs.accepted_stable_endpoint_run).sum()) if len(runs) else 0,
            "OTHER_runs": int(((runs.confirmed_endpoint_label == "OTHER_6C") & runs.accepted_stable_endpoint_run).sum()) if len(runs) else 0,
        }
    except Exception as exc:
        return {
            "ok": False,
            "surface": task.get("surface"),
            "replicate": task.get("replicate"),
            "error": f"{type(exc).__name__}: {exc}",
            "traceback": traceback.format_exc(),
        }


def build_endpoint_graph(
    sidecar_dir: Path,
    output_dir: Path,
    calibration: dict[str, Any],
    config: dict,
    workers: int = 30,
) -> pd.DataFrame:
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    tasks = []
    for surface, replicate in CASES:
        tasks.append({
            "surface": surface,
            "replicate": replicate,
            "sidecar": str(Path(sidecar_dir) / f"{surface}__{replicate}__core_topology.h5"),
            "output_h5": str(output / f"{surface}__{replicate}__endpoint_graph.h5"),
            "output_csv": str(output / f"{surface}__{replicate}__endpoint_runs.csv.gz"),
            "calibration": calibration,
            "config": config,
        })
    rows: list[dict[str, Any]] = []
    with cf.ProcessPoolExecutor(max_workers=min(max(1, int(workers)), len(tasks))) as pool:
        future_map = {pool.submit(_worker, task): task for task in tasks}
        for future in cf.as_completed(future_map):
            result = future.result()
            rows.append(result)
            print(
                f"[endpoint graph] {result.get('surface')} {result.get('replicate')} "
                f"ok={result.get('ok')}",
                flush=True,
            )
    table = pd.DataFrame(rows).sort_values(["surface", "replicate"]).reset_index(drop=True)
    table.to_csv(output / "endpoint_graph_manifest.csv", index=False)
    failures = table[~table.ok.astype(bool)]
    if len(failures):
        failures.to_json(output / "ENDPOINT_GRAPH_ERRORS.json", orient="records", indent=2)
        raise RuntimeError(f"{len(failures)} baseline endpoint graphs failed")
    return table
