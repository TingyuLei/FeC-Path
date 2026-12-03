from __future__ import annotations

import concurrent.futures as cf
import json
import sys
import traceback
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd

from .common import CASES


def _bootstrap_imports(package_root: Path):
    from ..raw.xyz import iter_xyz, read_first
    from ..raw.pbc import minimum_image
    from ..raw.registration import map_frame_to_reference, select_global_anchor_ids
    return iter_xyz, read_first, minimum_image, map_frame_to_reference, select_global_anchor_ids


def _worker(task: dict[str, Any]) -> dict[str, Any]:
    try:
        package_root = Path(task["package_root"])
        descriptor = Path(task["descriptor"])
        output = Path(task["output"])
        config = json.loads((package_root / "config" / "defaults.json").read_text(encoding="utf-8"))
        registration = config["registration"]
        iter_xyz, read_first, minimum_image, map_frame_to_reference, select_global_anchor_ids = (
            _bootstrap_imports(package_root)
        )

        with h5py.File(descriptor, "r") as source:
            if not bool(source.attrs.get("complete", False)):
                raise ValueError(f"Incomplete descriptor: {descriptor}")
            trajectory = Path(str(source.attrs.get("trajectory", ""))).resolve()
            if not trajectory.is_file():
                raise FileNotFoundError(trajectory)
            time_ps = np.asarray(source["time_ps"][:], dtype=np.float64)
            wrapped = np.asarray(source["carbon_xyz_A"][:], dtype=np.float64)
            carbon_global = np.asarray(source["carbon_global_ids"][:], dtype=np.int32)
            fe_global = np.asarray(source["fe_global_ids"][:], dtype=np.int32)
            n_frames, n_carbons, _ = wrapped.shape

            first = read_first(trajectory)
            if first.lattice is None:
                raise ValueError(f"XYZ lacks Lattice: {trajectory}")
            reference_fe = np.asarray(first.positions[fe_global], dtype=np.float64)
            pbc = (bool(first.pbc[0]), bool(first.pbc[1]), False)
            global_anchor_ids = select_global_anchor_ids(
                reference_fe,
                int(registration["global_anchor_count"]),
                float(registration.get("global_anchor_layer_tolerance_A", 0.75)),
            )

            output.parent.mkdir(parents=True, exist_ok=True)
            partial = output.with_suffix(".h5.partial")
            if partial.exists():
                partial.unlink()

            with h5py.File(partial, "w") as target:
                target.attrs.update({
                    "complete": False,
                    "schema_version": "registered_coordinate_sidecar_v1",
                    "surface": task["surface"],
                    "replicate": task["replicate"],
                    "trajectory": str(trajectory),
                    "source_descriptor": str(descriptor.resolve()),
                    "coordinate_semantics": (
                        "global_affine_reference_mapping_plus_local_neighbor_Fe_translation"
                    ),
                    "site_index_semantics": "not_generated_not_used_as_event_gate",
                    "n_frames": n_frames,
                    "n_carbons": n_carbons,
                })
                target.create_dataset("time_ps", data=time_ps)
                chunk_frames = min(16, n_frames)
                chunks_xyz = (chunk_frames, n_carbons, 3)
                chunks_2d = (chunk_frames, n_carbons)
                registered_ds = target.create_dataset(
                    "registered_xyz_A",
                    shape=(n_frames, n_carbons, 3),
                    dtype="f4",
                    chunks=chunks_xyz,
                    compression="lzf",
                    shuffle=True,
                )
                unwrapped_ds = target.create_dataset(
                    "unwrapped_xyz_A",
                    shape=(n_frames, n_carbons, 3),
                    dtype="f4",
                    chunks=chunks_xyz,
                    compression="lzf",
                    shuffle=True,
                )
                fit_rms_ds = target.create_dataset(
                    "local_lattice_fit_rms_A",
                    shape=(n_frames, n_carbons),
                    dtype="f4",
                    chunks=chunks_2d,
                    compression="lzf",
                    shuffle=True,
                )
                fit_ok_ds = target.create_dataset(
                    "local_lattice_fit_ok",
                    shape=(n_frames, n_carbons),
                    dtype="u1",
                    chunks=chunks_2d,
                    compression="lzf",
                    shuffle=True,
                )
                global_fit_ok_ds = target.create_dataset(
                    "global_lattice_fit_ok",
                    shape=(n_frames,),
                    dtype="u1",
                    chunks=(min(256, n_frames),),
                    compression="lzf",
                    shuffle=True,
                )
                global_fit_rms_ds = target.create_dataset(
                    "global_lattice_fit_rms_A",
                    shape=(n_frames,),
                    dtype="f4",
                    chunks=(min(256, n_frames),),
                    compression="lzf",
                    shuffle=True,
                )

                previous_wrapped = None
                previous_unwrapped = None
                count = 0
                local_anchor_count = int(registration["local_anchor_count"])
                global_limit = float(registration["global_residual_limit_A"])
                local_limit = float(registration["local_residual_limit_A"])

                for frame in iter_xyz(trajectory):
                    index = int(frame.index)
                    if index >= n_frames:
                        break
                    if frame.lattice is None:
                        raise ValueError(f"Missing lattice at frame {index}")
                    cell = np.asarray(frame.lattice, dtype=np.float64)
                    current_wrapped = wrapped[index]
                    if index == 0:
                        current_unwrapped = current_wrapped.copy()
                    else:
                        current_unwrapped = (
                            previous_unwrapped
                            + minimum_image(
                                current_wrapped - previous_wrapped,
                                cell,
                                pbc,
                            )
                        )
                    neighbour_ids = np.asarray(
                        source[
                            "neighbor_fe_local_ids"
                        ][index, :, :local_anchor_count],
                        dtype=np.int32,
                    )
                    current_fe = np.asarray(
                        frame.positions[fe_global], dtype=np.float64
                    )
                    mapped, local_rms, fit = map_frame_to_reference(
                        reference_fe,
                        current_fe,
                        current_unwrapped,
                        neighbour_ids,
                        cell,
                        pbc,
                        global_anchor_ids,
                        global_limit,
                    )
                    local_ok = (
                        bool(fit.ok)
                        & np.isfinite(local_rms)
                        & (local_rms <= local_limit + 1e-12)
                    )
                    registered_ds[index] = mapped.astype(np.float32)
                    unwrapped_ds[index] = current_unwrapped.astype(np.float32)
                    fit_rms_ds[index] = local_rms.astype(np.float32)
                    fit_ok_ds[index] = local_ok.astype(np.uint8)
                    global_fit_ok_ds[index] = np.uint8(bool(fit.ok))
                    global_fit_rms_ds[index] = np.float32(fit.rms_A)

                    previous_wrapped = current_wrapped
                    previous_unwrapped = current_unwrapped
                    count = index + 1
                    if count % 500 == 0:
                        print(
                            f"[registered-coordinate layer REGISTER] {task['surface']} "
                            f"{task['replicate']} {count}/{n_frames}",
                            flush=True,
                        )

                if count != n_frames:
                    raise ValueError(
                        f"XYZ/HDF5 frame mismatch: xyz={count}, h5={n_frames}"
                    )
                target.attrs["complete"] = True
                target.attrs["global_anchor_count"] = int(len(global_anchor_ids))
                target.attrs["local_fit_ok_fraction"] = float(
                    np.mean(fit_ok_ds[:].astype(bool))
                )
                target.attrs["global_fit_ok_fraction"] = float(
                    np.mean(global_fit_ok_ds[:].astype(bool))
                )

            partial.replace(output)

        return {
            "ok": True,
            "surface": task["surface"],
            "replicate": task["replicate"],
            "registered_sidecar": str(output.resolve()),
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


def build_registered_coordinate_sidecars(
    descriptor_dir: Path,
    output_dir: Path,
    package_root: Path,
    workers: int = 30,
) -> pd.DataFrame:
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    tasks = []
    for surface, replicate in CASES:
        tasks.append({
            "surface": surface,
            "replicate": replicate,
            "descriptor": str(
                Path(descriptor_dir) / f"{surface}__{replicate}.h5"
            ),
            "output": str(
                output / f"{surface}__{replicate}__registered.h5"
            ),
            "package_root": str(Path(package_root).resolve()),
        })
    rows: list[dict[str, Any]] = []
    with cf.ProcessPoolExecutor(
        max_workers=min(max(1, int(workers)), len(tasks))
    ) as pool:
        future_map = {pool.submit(_worker, task): task for task in tasks}
        for future in cf.as_completed(future_map):
            result = future.result()
            rows.append(result)
            print(
                f"[registered-coordinate layer REGISTER] {result.get('surface')} "
                f"{result.get('replicate')} ok={result.get('ok')}",
                flush=True,
            )
    table = pd.DataFrame(rows).sort_values(
        ["surface", "replicate"]
    ).reset_index(drop=True)
    table.to_csv(output / "registered_coordinate_manifest.csv", index=False)
    failures = table[~table.ok.astype(bool)]
    if len(failures):
        failures.to_json(
            output / "REGISTERED_COORDINATE_ERRORS.json",
            orient="records",
            indent=2,
        )
        raise RuntimeError(
            f"{len(failures)} registered-coordinate sidecars failed"
        )
    return table


def validate_registered_coordinate_sidecars(
    output_dir: Path,
) -> pd.DataFrame:
    rows = []
    for surface, replicate in CASES:
        path = (
            Path(output_dir)
            / f"{surface}__{replicate}__registered.h5"
        )
        complete = False
        frames = 0
        carbons = 0
        error = ""
        try:
            with h5py.File(path, "r") as h5:
                complete = bool(h5.attrs.get("complete", False))
                frames, carbons, xyz = h5["registered_xyz_A"].shape
                if xyz != 3:
                    raise ValueError("registered_xyz_A last dimension is not 3")
                required = all(
                    name in h5
                    for name in (
                        "registered_xyz_A",
                        "unwrapped_xyz_A",
                        "local_lattice_fit_ok",
                        "local_lattice_fit_rms_A",
                    )
                )
                complete = complete and required
        except Exception as exc:
            error = f"{type(exc).__name__}: {exc}"
        rows.append({
            "surface": surface,
            "replicate": replicate,
            "sidecar": str(path),
            "complete": complete,
            "frames": frames,
            "carbons": carbons,
            "error": error,
        })
    return pd.DataFrame(rows)
