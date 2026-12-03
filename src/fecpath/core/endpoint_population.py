from __future__ import annotations

import concurrent.futures as cf
import traceback
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd

from .topology import LABEL_O, LABEL_OTHER, LABEL_TP
from .common import CASES, SURFACES, t_interval


def _nearest_indices(time_ps: np.ndarray, requested: np.ndarray) -> np.ndarray:
    indices = np.searchsorted(time_ps, requested)
    indices = np.clip(indices, 0, len(time_ps) - 1)
    left = np.maximum(indices - 1, 0)
    choose_left = np.abs(time_ps[left] - requested) < np.abs(time_ps[indices] - requested)
    indices[choose_left] = left[choose_left]
    return np.unique(indices.astype(np.int32))


def _fraction(mask: np.ndarray, denominator: np.ndarray) -> float:
    count = int(np.sum(denominator))
    return float(np.sum(mask & denominator) / count) if count else np.nan


def _worker(task: dict[str, Any]) -> dict[str, Any]:
    try:
        descriptor = Path(task["descriptor"])
        sidecar = Path(task["sidecar"])
        graph = Path(task["graph"])
        output = Path(task["output"])
        stride = float(task["stride"])
        threshold = float(task["threshold"])
        with h5py.File(descriptor, "r") as desc, h5py.File(sidecar, "r") as core, h5py.File(graph, "r") as endpoint:
            time_ps = np.asarray(desc["time_ps"][:], dtype=float)
            depth = np.asarray(desc["depth_layers"][:], dtype=np.float32)
            stable = np.asarray(endpoint["stable_endpoint_state_with_other"][:], dtype=np.int8)
            shell = np.asarray(core["shell_candidate_cn"][:], dtype=np.int8)
            q4 = np.asarray(core["q4_selected_six_core"][:], dtype=np.float32)
        requested = np.arange(time_ps[0], time_ps[-1] + stride * 0.5, stride)
        indices = _nearest_indices(time_ps, requested)
        rows = []
        for index in indices:
            state = stable[index]
            subsurface = np.isfinite(depth[index]) & (depth[index] >= threshold - 1e-12)
            o = state == LABEL_O
            tp = state == LABEL_TP
            other = state == LABEL_OTHER
            confirmed = o | tp
            classified = confirmed | other
            rows.append({
                "surface": task["surface"],
                "replicate": task["replicate"],
                "time_ps": float(time_ps[index]),
                "subsurface_threshold_layers": threshold,
                "current_subsurface_fraction_all_carbon": float(np.mean(subsurface)),
                "stable_O_fraction_all_carbon": float(np.mean(o)),
                "stable_TP_fraction_all_carbon": float(np.mean(tp)),
                "stable_OTHER_fraction_all_carbon": float(np.mean(other)),
                "stable_endpoint_classified_fraction": float(np.mean(confirmed)),
                "stable_endpoint_including_OTHER_fraction": float(np.mean(classified)),
                "intermediate_or_unresolved_fraction": float(1.0 - np.mean(classified)),
                "stable_O_fraction_among_subsurface_carbon": _fraction(o, subsurface),
                "stable_TP_fraction_among_subsurface_carbon": _fraction(tp, subsurface),
                "stable_OTHER_fraction_among_subsurface_carbon": _fraction(other, subsurface),
                "confirmed_endpoint_fraction_among_subsurface_carbon": _fraction(confirmed, subsurface),
                "O_fraction_among_stable_endpoints": float(np.sum(o & subsurface) / np.sum(confirmed & subsurface)) if np.any(confirmed & subsurface) else np.nan,
                "TP_fraction_among_stable_endpoints": float(np.sum(tp & subsurface) / np.sum(confirmed & subsurface)) if np.any(confirmed & subsurface) else np.nan,
                "shell_candidate_CN5_fraction_among_subsurface": _fraction(shell[index] == 5, subsurface),
                "shell_candidate_CN6_fraction_among_subsurface": _fraction(shell[index] == 6, subsurface),
                "shell_candidate_CN7_fraction_among_subsurface": _fraction(shell[index] == 7, subsurface),
                "shell_candidate_unresolved_fraction_among_subsurface": _fraction(shell[index] == 0, subsurface),
                "median_q4_stable_O": float(np.nanmedian(q4[index][o & subsurface])) if np.any(o & subsurface) else np.nan,
                "median_q4_stable_TP": float(np.nanmedian(q4[index][tp & subsurface])) if np.any(tp & subsurface) else np.nan,
            })
        table = pd.DataFrame(rows)
        output.parent.mkdir(parents=True, exist_ok=True)
        table.to_csv(output, index=False, compression="gzip")
        return {"ok": True, "surface": task["surface"], "replicate": task["replicate"], "output": str(output.resolve())}
    except Exception as exc:
        return {
            "ok": False,
            "surface": task.get("surface"),
            "replicate": task.get("replicate"),
            "error": f"{type(exc).__name__}: {exc}",
            "traceback": traceback.format_exc(),
        }


def run_endpoint_population(
    descriptor_dir: Path,
    sidecar_dir: Path,
    endpoint_graph_dir: Path,
    output_dir: Path,
    config: dict,
    workers: int = 30,
) -> dict[str, Any]:
    output = Path(output_dir)
    partitions = output / "partitions"
    partitions.mkdir(parents=True, exist_ok=True)
    tasks = []
    for surface, replicate in CASES:
        tasks.append({
            "surface": surface,
            "replicate": replicate,
            "descriptor": str(Path(descriptor_dir) / f"{surface}__{replicate}.h5"),
            "sidecar": str(Path(sidecar_dir) / f"{surface}__{replicate}__core_topology.h5"),
            "graph": str(Path(endpoint_graph_dir) / f"{surface}__{replicate}__endpoint_graph.h5"),
            "output": str(partitions / f"{surface}__{replicate}__endpoint_population.csv.gz"),
            "stride": float(config["kinetics"]["time_stride_ps"]),
            "threshold": float(config["kinetics"]["primary_threshold_layers"]),
        })
    rows = []
    with cf.ProcessPoolExecutor(max_workers=min(max(1, int(workers)), len(tasks))) as pool:
        future_map = {pool.submit(_worker, task): task for task in tasks}
        for future in cf.as_completed(future_map):
            result = future.result()
            rows.append(result)
            print(f"[endpoint population] {result.get('surface')} {result.get('replicate')} ok={result.get('ok')}", flush=True)
    manifest = pd.DataFrame(rows).sort_values(["surface", "replicate"]).reset_index(drop=True)
    manifest.to_csv(output / "endpoint_population_manifest.csv", index=False)
    failures = manifest[~manifest.ok.astype(bool)]
    if len(failures):
        failures.to_json(output / "ENDPOINT_POPULATION_ERRORS.json", orient="records", indent=2)
        raise RuntimeError(f"{len(failures)} baseline endpoint-population partitions failed")
    replicate = pd.concat([pd.read_csv(path, low_memory=False) for path in manifest.output], ignore_index=True)
    replicate.to_csv(output / "endpoint_population_by_replicate.csv.gz", index=False, compression="gzip")
    metrics = [column for column in replicate.columns if column not in {"surface", "replicate", "time_ps", "subsurface_threshold_layers"}]
    surface_rows = []
    for (surface, time), group in replicate.groupby(["surface", "time_ps"], sort=False):
        for metric in metrics:
            values = pd.to_numeric(group[metric], errors="coerce").to_numpy(float)
            values = values[np.isfinite(values)]
            mean, low, high = t_interval(values)
            surface_rows.append({
                "surface": surface,
                "time_ps": float(time),
                "metric": metric,
                "replicate_mean": mean,
                "replicate_ci95_low": low,
                "replicate_ci95_high": high,
                "n_replicates": len(values),
                "subsurface_threshold_layers": float(config["kinetics"]["primary_threshold_layers"]),
            })
    surface = pd.DataFrame(surface_rows)
    surface.to_csv(output / "endpoint_population_by_surface.csv", index=False)
    return {"successful_cases": int(manifest.ok.sum()), "replicate_rows": int(len(replicate))}
