"""Build the raw shell-gap / Fe-ID descriptor schema directly from XYZ."""
from __future__ import annotations

import hashlib
import json
import math
import traceback
from pathlib import Path
from typing import Any

import h5py
import numpy as np
from scipy.spatial import cKDTree

from .geometry import feature_from_vectors, geometry_scores, prototype_from_xyz
from .xyz import iter_xyz
from .input import time_ps


def _fingerprint(path: Path, config: dict) -> str:
    stat = path.stat()
    payload = f"{path.resolve()}|{stat.st_size}|{stat.st_mtime_ns}|{json.dumps(config, sort_keys=True)}"
    return hashlib.sha256(payload.encode()).hexdigest()


def _layer_reference(fe_xyz: np.ndarray) -> tuple[np.ndarray, float]:
    z = np.asarray(fe_xyz[:, 2], float)
    order = np.argsort(z)
    groups = np.split(order, np.flatnonzero(np.diff(z[order]) > 0.35) + 1)
    groups = [group for group in groups if len(group)]
    if len(groups) >= 2:
        centers = np.asarray([np.median(z[group]) for group in groups])
        gaps = np.diff(np.sort(centers))
        gaps = gaps[(gaps > 0.25) & (gaps < 3.5)]
        spacing = float(np.median(gaps)) if len(gaps) else 1.5
        minimum = max(8, int(math.ceil(0.008 * len(z))))
        selected: list[int] = []
        for group in groups[::-1]:
            selected.extend(group.tolist())
            if len(selected) >= minimum:
                break
        return np.asarray(sorted(set(selected)), dtype=int), spacing
    count = max(8, int(math.ceil(0.02 * len(z))))
    return np.argsort(z)[-count:].astype(int), 1.5


def _tiled_fe(fe_xyz: np.ndarray, cell: np.ndarray, pbc: tuple[bool, bool, bool]) -> tuple[np.ndarray, np.ndarray]:
    shifts = []
    for i in (-1, 0, 1) if pbc[0] else (0,):
        for j in (-1, 0, 1) if pbc[1] else (0,):
            for k in (-1, 0, 1) if pbc[2] else (0,):
                shifts.append(i * cell[0] + j * cell[1] + k * cell[2])
    ids = np.arange(len(fe_xyz), dtype=np.int32)
    return np.concatenate([fe_xyz + shift for shift in shifts], axis=0), np.tile(ids, len(shifts))


def _nearest_unique_fe(carbon_xyz: np.ndarray, fe_xyz: np.ndarray, cell: np.ndarray,
                       pbc: tuple[bool, bool, bool], ranks: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    tiled, original = _tiled_fe(fe_xyz, cell, pbc)
    query_count = min(len(tiled), max(ranks * 4, ranks + 16))
    distances_raw, indices_raw = cKDTree(tiled).query(carbon_xyz, k=query_count, workers=1)
    if query_count == 1:
        distances_raw = distances_raw[:, None]
        indices_raw = indices_raw[:, None]
    count = len(carbon_xyz)
    distances = np.full((count, ranks), np.nan, dtype=np.float32)
    ids = np.full((count, ranks), -1, dtype=np.int32)
    vectors = np.full((count, ranks, 3), np.nan, dtype=np.float64)
    for carbon in range(count):
        used: set[int] = set()
        slot = 0
        for rank in range(query_count):
            tile_index = int(indices_raw[carbon, rank])
            fe_id = int(original[tile_index])
            if fe_id in used:
                continue
            used.add(fe_id)
            distances[carbon, slot] = float(distances_raw[carbon, rank])
            ids[carbon, slot] = fe_id
            vectors[carbon, slot] = tiled[tile_index] - carbon_xyz[carbon]
            slot += 1
            if slot == ranks:
                break
        if slot != ranks:
            raise RuntimeError(f"only {slot} unique Fe neighbours found; need {ranks}")
    return distances, ids, vectors


def _resizable(h5: h5py.File, name: str, tail: tuple[int, ...], dtype: str, chunk: int) -> h5py.Dataset:
    return h5.create_dataset(name, shape=(0,) + tail, maxshape=(None,) + tail,
                             chunks=(chunk,) + tail, dtype=dtype, compression="lzf", shuffle=True)


def _append(dataset: h5py.Dataset, values: list[Any]) -> None:
    if not values:
        return
    start = dataset.shape[0]
    data = np.asarray(values)
    dataset.resize(start + len(data), axis=0)
    dataset[start:start + len(data)] = data
    values.clear()


def build_raw_descriptor(task: dict[str, Any]) -> dict[str, Any]:
    """Process-safe worker. The only input is one repeat-fin XYZ trajectory."""
    try:
        path = Path(task["trajectory"])
        output = Path(task["descriptor_file"])
        config = task["config"]
        output.parent.mkdir(parents=True, exist_ok=True)
        fingerprint = _fingerprint(path, config)
        if output.is_file() and not task.get("force", False):
            try:
                with h5py.File(output, "r") as h5:
                    if h5.attrs.get("complete", False) and h5.attrs.get("raw_source_fingerprint", "") == fingerprint:
                        return {"ok": True, "skipped": True, "descriptor_file": str(output), "surface": task["surface"], "replicate": task["replicate"],
                                "n_frames": int(h5.attrs["n_frames"]), "n_carbons": int(h5.attrs["n_c"])}
            except OSError:
                pass
        partial = output.with_suffix(".h5.partial")
        if partial.exists():
            partial.unlink()

        frames = iter_xyz(path)
        first = next(frames)
        if first.lattice is None:
            raise ValueError("raw XYZ lacks Lattice= cell")
        fe_global = np.flatnonzero(first.symbols == "Fe").astype(np.int32)
        carbon_global = np.flatnonzero(first.symbols == "C").astype(np.int32)
        if len(fe_global) < 8 or len(carbon_global) < 1:
            raise ValueError(f"requires >=8 Fe and >=1 C; found Fe={len(fe_global)}, C={len(carbon_global)}")
        top_local, spacing = _layer_reference(first.positions[fe_global])
        top_global = fe_global[top_local]
        root = Path(task["project_root"])
        prototypes = {"O": prototype_from_xyz(root / "o-o.xyz", "O"), "TP": prototype_from_xyz(root / "tp-o.xyz", "TP")}
        ranks = int(config["neighbor_ranks"])
        chunk = int(config["chunk_frames"])
        count_c = len(carbon_global)
        datasets: dict[str, h5py.Dataset]
        with h5py.File(partial, "w") as h5:
            h5.attrs.update({
                "complete": False, "raw_source_fingerprint": fingerprint, "surface": task["surface"], "replicate": task["replicate"],
                "trajectory": str(path.resolve()), "n_atoms": int(len(first.symbols)), "n_fe": int(len(fe_global)), "n_c": int(count_c),
                "layer_spacing_A": float(spacing), "analysis_pbc": "T T F", "descriptor_schema": "raw_descriptor_v1",
            })
            h5.create_dataset("carbon_global_ids", data=carbon_global)
            h5.create_dataset("fe_global_ids", data=fe_global)
            h5.create_dataset("top_reference_global_ids", data=top_global)
            datasets = {
                "time_ps": _resizable(h5, "time_ps", (), "f8", chunk),
                "surface_z_A": _resizable(h5, "surface_z_A", (), "f4", chunk),
                "depth_layers": _resizable(h5, "depth_layers", (count_c,), "f4", chunk),
                "carbon_xyz_A": _resizable(h5, "carbon_xyz_A", (count_c, 3), "f4", chunk),
                "neighbor_distances_A": _resizable(h5, "neighbor_distances_A", (count_c, ranks), "f4", chunk),
                "neighbor_fe_local_ids": _resizable(h5, "neighbor_fe_local_ids", (count_c, ranks), "i4", chunk),
                "geometry_signed": _resizable(h5, "geometry_signed", (count_c,), "f4", chunk),
                "geometry_margin": _resizable(h5, "geometry_margin", (count_c,), "f4", chunk),
            }
            buffers: dict[str, list[Any]] = {name: [] for name in datasets}

            def process(frame) -> None:
                if frame.lattice is None:
                    raise ValueError(f"frame {frame.index} lacks Lattice= cell")
                if not np.array_equal(frame.symbols, first.symbols):
                    raise ValueError(f"atom order/species changed at frame {frame.index}")
                fe_xyz = frame.positions[fe_global]
                carbon_xyz = frame.positions[carbon_global]
                slab_pbc = (bool(frame.pbc[0]), bool(frame.pbc[1]), False)
                distances, neighbor_ids, vectors = _nearest_unique_fe(carbon_xyz, fe_xyz, np.asarray(frame.lattice, float), slab_pbc, ranks)
                signed = np.empty(count_c, dtype=np.float32)
                margin = np.empty(count_c, dtype=np.float32)
                for carbon in range(count_c):
                    q4, cosine, bond_cv = feature_from_vectors(vectors[carbon, :6])
                    _, _, signed[carbon], margin[carbon] = geometry_scores(q4, cosine, bond_cv, prototypes)
                surface_z = float(np.median(frame.positions[top_global, 2]))
                buffers["time_ps"].append(time_ps(frame.comment, frame.index, float(config["default_frame_dt_ps"])))
                buffers["surface_z_A"].append(surface_z)
                buffers["depth_layers"].append(((surface_z - carbon_xyz[:, 2]) / spacing).astype(np.float32))
                buffers["carbon_xyz_A"].append(carbon_xyz.astype(np.float32))
                buffers["neighbor_distances_A"].append(distances)
                buffers["neighbor_fe_local_ids"].append(neighbor_ids)
                buffers["geometry_signed"].append(signed)
                buffers["geometry_margin"].append(margin)
                if len(buffers["time_ps"]) >= chunk:
                    for name, dataset in datasets.items():
                        _append(dataset, buffers[name])
                    h5.flush()

            process(first)
            for frame in frames:
                process(frame)
            for name, dataset in datasets.items():
                _append(dataset, buffers[name])
            times = np.asarray(h5["time_ps"][:], float)
            h5.attrs["n_frames"] = int(len(times))
            h5.attrs["duration_ps"] = float(times[-1] - times[0]) if len(times) > 1 else 0.0
            h5.attrs["median_frame_dt_ps"] = float(np.median(np.diff(times))) if len(times) > 1 else float(config["default_frame_dt_ps"])
            h5.attrs["complete"] = True
        partial.replace(output)
        return {"ok": True, "skipped": False, "descriptor_file": str(output.resolve()), "surface": task["surface"], "replicate": task["replicate"],
                "n_frames": int(len(times)), "n_carbons": int(count_c), "duration_ps": float(times[-1] - times[0]) if len(times) > 1 else 0.0}
    except Exception as exc:
        return {"ok": False, "surface": task.get("surface"), "replicate": task.get("replicate"), "trajectory": task.get("trajectory"),
                "descriptor_file": task.get("descriptor_file"), "error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()}
