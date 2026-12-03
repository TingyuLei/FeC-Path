from __future__ import annotations

import concurrent.futures as cf
import hashlib
import json
import traceback
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd

from ..raw.xyz import iter_xyz, parse_time_ps
from .geometry import minimum_image, rank_gap_state
from .topology import (
    LABEL_O,
    LABEL_OTHER,
    LABEL_TP,
    LABEL_UNRESOLVED,
    build_calibration,
    select_core_from_first_seven,
)
from .common import CASES


def _fingerprint(raw: Path, descriptor: Path, config: dict, calibration: dict) -> str:
    rs, ds = raw.stat(), descriptor.stat()
    payload = {
        "schema": "q4_topology_core_schema_1",
        "raw": [str(raw.resolve()), rs.st_size, rs.st_mtime_ns],
        "descriptor": [str(descriptor.resolve()), ds.st_size, ds.st_mtime_ns],
        "endpoint_core": config["endpoint_core"],
        "coordination": config["coordination"],
        "calibration": calibration,
    }
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()


def _worker(task: dict[str, Any]) -> dict[str, Any]:
    try:
        raw = Path(task["raw"])
        descriptor = Path(task["descriptor"])
        output = Path(task["output"])
        surface = task["surface"]
        replicate = task["replicate"]
        config = task["config"]
        calibration = task["calibration"]
        output.parent.mkdir(parents=True, exist_ok=True)
        partial = output.with_suffix(".h5.partial")
        if partial.exists():
            partial.unlink()
        fingerprint = _fingerprint(raw, descriptor, config, calibration)

        with h5py.File(descriptor, "r") as source:
            if not bool(source.attrs.get("complete", False)):
                raise ValueError(f"Incomplete descriptor: {descriptor}")
            time_ps = np.asarray(source["time_ps"][:], dtype=np.float64)
            n_frames = len(time_ps)
            n_carbons = source["neighbor_distances_A"].shape[1]
            fe_global = np.asarray(source["fe_global_ids"][:], dtype=np.int32)
            carbon_global = np.asarray(source["carbon_global_ids"][:], dtype=np.int32)
            chunk_frames = int(config["sidecar"]["chunk_frames"])
            chunks_2d = (min(chunk_frames, n_frames), n_carbons)
            chunks_3d6 = (min(chunk_frames, n_frames), n_carbons, 6)

            with h5py.File(partial, "w") as target:
                target.attrs.update({
                    "complete": False,
                    "schema_version": "q4_topology_core_schema_1",
                    "surface": surface,
                    "replicate": replicate,
                    "trajectory": str(raw.resolve()),
                    "source_descriptor": str(descriptor.resolve()),
                    "raw_source_fingerprint": fingerprint,
                    "n_frames": n_frames,
                    "n_carbons": n_carbons,
                    "calibration_status": calibration["calibration_status"],
                })
                target.create_dataset("time_ps", data=time_ps)
                datasets = {
                    "q4_selected_six_core": target.create_dataset(
                        "q4_selected_six_core", (n_frames, n_carbons), "f4",
                        chunks=chunks_2d, compression="lzf", shuffle=True
                    ),
                    "o_template_rms": target.create_dataset(
                        "o_template_rms", (n_frames, n_carbons), "f4",
                        chunks=chunks_2d, compression="lzf", shuffle=True
                    ),
                    "tp_template_rms": target.create_dataset(
                        "tp_template_rms", (n_frames, n_carbons), "f4",
                        chunks=chunks_2d, compression="lzf", shuffle=True
                    ),
                    "template_margin": target.create_dataset(
                        "template_margin", (n_frames, n_carbons), "f4",
                        chunks=chunks_2d, compression="lzf", shuffle=True
                    ),
                    "shell_candidate_cn": target.create_dataset(
                        "shell_candidate_cn", (n_frames, n_carbons), "i1",
                        chunks=chunks_2d, compression="lzf", shuffle=True
                    ),
                    "shell_gap_dominance": target.create_dataset(
                        "shell_gap_dominance", (n_frames, n_carbons), "f4",
                        chunks=chunks_2d, compression="lzf", shuffle=True
                    ),
                    "selected_core_rank_indices": target.create_dataset(
                        "selected_core_rank_indices", (n_frames, n_carbons, 6), "i1",
                        chunks=chunks_3d6, compression="lzf", shuffle=True
                    ),
                    "selected_core_fe_local_ids": target.create_dataset(
                        "selected_core_fe_local_ids", (n_frames, n_carbons, 6), "i4",
                        chunks=chunks_3d6, compression="lzf", shuffle=True
                    ),
                    "omitted_rank_from_first_seven": target.create_dataset(
                        "omitted_rank_from_first_seven", (n_frames, n_carbons), "u1",
                        chunks=chunks_2d, compression="lzf", shuffle=True
                    ),
                    "cap_fe_local_id": target.create_dataset(
                        "cap_fe_local_id", (n_frames, n_carbons), "i4",
                        chunks=chunks_2d, compression="lzf", shuffle=True
                    ),
                    "static_cap_present": target.create_dataset(
                        "static_cap_present", (n_frames, n_carbons), "u1",
                        chunks=chunks_2d, compression="lzf", shuffle=True
                    ),
                    "endpoint_frame_class": target.create_dataset(
                        "endpoint_frame_class", (n_frames, n_carbons), "i1",
                        chunks=chunks_2d, compression="lzf", shuffle=True
                    ),
                }

                frame_count = 0
                first_symbols = None
                dt = float(np.median(np.diff(time_ps))) if n_frames > 1 else 0.01
                for frame in iter_xyz(raw):
                    if frame_count >= n_frames:
                        raise ValueError("Raw trajectory has more frames than descriptor")
                    if frame.lattice is None:
                        raise ValueError(f"Frame {frame.index} lacks Lattice")
                    if first_symbols is None:
                        first_symbols = frame.symbols.copy()
                    elif not np.array_equal(frame.symbols, first_symbols):
                        raise ValueError(f"Atom order changed at frame {frame.index}")
                    raw_time = parse_time_ps(frame.comment, frame.index, dt)
                    if abs(raw_time - time_ps[frame_count]) > max(1e-6, dt * 0.25):
                        raise ValueError(f"Time mismatch at frame {frame_count}")

                    fe_xyz = frame.positions[fe_global]
                    carbon_xyz = frame.positions[carbon_global]
                    ranked_ids = np.asarray(
                        source["neighbor_fe_local_ids"][frame_count, :, :8], dtype=np.int32
                    )
                    distances = np.asarray(
                        source["neighbor_distances_A"][frame_count, :, :8], dtype=np.float64
                    )
                    selected_fe = fe_xyz[ranked_ids]
                    vectors = minimum_image(
                        selected_fe - carbon_xyz[:, None, :],
                        np.asarray(frame.lattice, dtype=np.float64),
                        (bool(frame.pbc[0]), bool(frame.pbc[1]), False),
                    )
                    shell, dominance, _ = rank_gap_state(
                        distances,
                        dominance_threshold=float(
                            config["coordination"]["primary_rank_gap_dominance"]
                        ),
                        absolute_gap_threshold=float(
                            config["coordination"]["minimum_winning_log_gap"]
                        ),
                    )
                    selected = select_core_from_first_seven(
                        vectors[:, :7, :],
                        distances[:, :7],
                        shell,
                        calibration,
                        float(config["endpoint_core"]["maximum_sixth_neighbor_distance_A"]),
                    )
                    rank_index = selected["selected_rank_indices"]
                    core_ids = np.take_along_axis(ranked_ids[:, :7], rank_index, axis=1)
                    omitted = selected["omitted_rank"]
                    cap = np.take_along_axis(
                        ranked_ids[:, :7], omitted[:, None].astype(np.int64), axis=1
                    )[:, 0]
                    static_cap = (shell == 7).astype(np.uint8)
                    label = selected["label"].astype(np.int8)
                    # CN5 and unresolved are path frames, not stable endpoint candidates.
                    label[(shell == 5) | (shell == 0)] = LABEL_UNRESOLVED

                    datasets["q4_selected_six_core"][frame_count] = selected["q4"]
                    datasets["o_template_rms"][frame_count] = selected["o_template_rms"]
                    datasets["tp_template_rms"][frame_count] = selected["tp_template_rms"]
                    datasets["template_margin"][frame_count] = selected["template_margin"]
                    datasets["shell_candidate_cn"][frame_count] = shell
                    datasets["shell_gap_dominance"][frame_count] = dominance
                    datasets["selected_core_rank_indices"][frame_count] = rank_index
                    datasets["selected_core_fe_local_ids"][frame_count] = core_ids
                    datasets["omitted_rank_from_first_seven"][frame_count] = omitted
                    datasets["cap_fe_local_id"][frame_count] = cap
                    datasets["static_cap_present"][frame_count] = static_cap
                    datasets["endpoint_frame_class"][frame_count] = label
                    frame_count += 1
                    every = max(1, int(config["sidecar"]["progress_every_frames"]))
                    if frame_count % every == 0:
                        print(
                            f"[local structure] {surface} {replicate}: "
                            f"{frame_count}/{n_frames}",
                            flush=True,
                        )
                if frame_count != n_frames:
                    raise ValueError(f"Raw frame count {frame_count} != descriptor {n_frames}")
                target.attrs["complete"] = True

        partial.replace(output)
        return {
            "ok": True,
            "surface": surface,
            "replicate": replicate,
            "sidecar": str(output.resolve()),
            "n_frames": n_frames,
            "n_carbons": n_carbons,
        }
    except Exception as exc:
        return {
            "ok": False,
            "surface": task.get("surface"),
            "replicate": task.get("replicate"),
            "error": f"{type(exc).__name__}: {exc}",
            "traceback": traceback.format_exc(),
        }


def build_sidecars(
    project_root: Path,
    package_root: Path,
    descriptor_dir: Path,
    output_dir: Path,
    config: dict,
    workers: int = 30,
) -> pd.DataFrame:
    root = Path(project_root).resolve()
    output = Path(output_dir).resolve()
    output.mkdir(parents=True, exist_ok=True)
    calibration = build_calibration(root, package_root, config)
    (output / "calibration.json").write_text(
        json.dumps(calibration, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    tasks = []
    for surface, replicate in CASES:
        tasks.append({
            "surface": surface,
            "replicate": replicate,
            "raw": str(root / "repeat-fin" / surface.replace("Fe", "") / f"{replicate}.xyz"),
            "descriptor": str(Path(descriptor_dir) / f"{surface}__{replicate}.h5"),
            "output": str(output / f"{surface}__{replicate}__core_topology.h5"),
            "config": config,
            "calibration": calibration,
        })
    rows: list[dict[str, Any]] = []
    with cf.ProcessPoolExecutor(max_workers=min(max(1, int(workers)), len(tasks))) as pool:
        future_map = {pool.submit(_worker, task): task for task in tasks}
        for future in cf.as_completed(future_map):
            result = future.result()
            rows.append(result)
            print(
                f"[local structure] {result.get('surface')} {result.get('replicate')} "
                f"ok={result.get('ok')}",
                flush=True,
            )
    table = pd.DataFrame(rows).sort_values(["surface", "replicate"]).reset_index(drop=True)
    table.to_csv(output / "sidecar_manifest.csv", index=False)
    failures = table[~table.ok.astype(bool)]
    if len(failures):
        failures.to_json(output / "SIDECAR_ERRORS.json", orient="records", indent=2)
        raise RuntimeError(f"{len(failures)} baseline sidecars failed")
    return table
