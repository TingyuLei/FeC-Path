from __future__ import annotations

import itertools
import json
from pathlib import Path
from typing import Any, Iterable

import numpy as np
import pandas as pd

from ..raw.xyz import iter_xyz
from .geometry import minimum_image, q4_from_vectors

LABEL_TP = np.int8(-1)
LABEL_UNRESOLVED = np.int8(0)
LABEL_O = np.int8(1)
LABEL_OTHER = np.int8(2)

SUBSETS_7_CHOOSE_6 = np.asarray(
    [[index for index in range(7) if index != omitted] for omitted in range(7)],
    dtype=np.int8,
)


def normalized_vectors(vectors: np.ndarray) -> np.ndarray:
    values = np.asarray(vectors, dtype=np.float64)
    norms = np.linalg.norm(values, axis=-1, keepdims=True)
    return values / np.maximum(norms, 1e-12)


def pairwise_cosine_spectrum(vectors: np.ndarray) -> np.ndarray:
    """Rotation/permutation-invariant positive topology descriptor.

    Returns the 15 sorted pairwise cosines for a six-coordinate core.
    """
    unit = normalized_vectors(vectors)
    cosine = np.einsum("...ik,...jk->...ij", unit, unit, optimize=True)
    indices = np.triu_indices(6, 1)
    spectrum = cosine[..., indices[0], indices[1]]
    return np.sort(np.clip(spectrum, -1.0, 1.0), axis=-1)


def ideal_o_vectors() -> np.ndarray:
    return np.asarray(
        [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]],
        dtype=np.float64,
    )


def ideal_tp_vectors() -> np.ndarray:
    # Eclipsed trigonal prism. Actual production threshold is calibrated by
    # reference structures/path endpoints, not by this ideal alone.
    angles = np.deg2rad([0.0, 120.0, 240.0])
    top = np.column_stack([np.cos(angles), np.sin(angles), np.ones(3)])
    bottom = np.column_stack([np.cos(angles), np.sin(angles), -np.ones(3)])
    return np.vstack([top, bottom]).astype(np.float64)


def spectrum_rms(spectrum: np.ndarray, template: np.ndarray) -> np.ndarray:
    return np.sqrt(np.mean((np.asarray(spectrum) - np.asarray(template)) ** 2, axis=-1))


def _frame_carbon_spectra(path: Path, frame_indices: Iterable[int] | None = None) -> list[dict[str, Any]]:
    requested = None if frame_indices is None else {int(value) for value in frame_indices}
    rows: list[dict[str, Any]] = []
    for frame in iter_xyz(Path(path)):
        if requested is not None and frame.index not in requested:
            continue
        if frame.lattice is None:
            raise ValueError(f"Missing lattice in {path}, frame {frame.index}")
        carbon = frame.positions[frame.symbols == "C"]
        iron = frame.positions[frame.symbols == "Fe"]
        if len(iron) < 8:
            raise ValueError(f"At least eight Fe atoms are required in {path}")
        for carbon_index, position in enumerate(carbon):
            vectors_all = minimum_image(iron - position, frame.lattice, frame.pbc)
            order = np.argsort(np.linalg.norm(vectors_all, axis=1))
            core = vectors_all[order[:6]]
            rows.append({
                "file": path.name,
                "frame": frame.index,
                "carbon_local_index": carbon_index,
                "q4": float(q4_from_vectors(core[None, ...])[0]),
                "spectrum": pairwise_cosine_spectrum(core[None, ...])[0],
                "d6_A": float(np.linalg.norm(vectors_all[order[5]])),
                "d7_A": float(np.linalg.norm(vectors_all[order[6]])),
            })
    return rows


def _medoid(spectra: np.ndarray) -> np.ndarray:
    values = np.asarray(spectra, dtype=np.float64)
    if len(values) == 1:
        return values[0]
    distances = np.sqrt(np.mean((values[:, None, :] - values[None, :, :]) ** 2, axis=-1))
    return values[int(np.argmin(np.mean(distances, axis=1)))]


def _expected_family(filename: str) -> str | None:
    name = filename.lower().replace("-", "_")
    if "epsilon" in name or "eps" in name or "fe2c" in name:
        return "O"
    if any(token in name for token in ("theta", "fe3c", "chi", "fe5c2", "fe7c3")):
        return "TP"
    return None


def build_calibration(project_root: Path, package_root: Path, config: dict) -> dict[str, Any]:
    root = Path(project_root)
    fixtures = Path(package_root) / "references" / "pathways"
    oo = root / "o-o.xyz"
    tpo = root / "tp-o.xyz"
    if not oo.is_file():
        oo = fixtures / "o-o.xyz"
    if not tpo.is_file():
        tpo = fixtures / "tp-o.xyz"

    o_rows = _frame_carbon_spectra(oo, [0, 4]) + _frame_carbon_spectra(tpo, [4])
    tp_rows = _frame_carbon_spectra(tpo, [0])
    standard_rows: list[dict[str, Any]] = []
    standard_dir = root / "reference_structures"
    if standard_dir.is_dir():
        for path in sorted(standard_dir.glob("*.xyz")):
            family = _expected_family(path.name)
            if family is None:
                continue
            rows = _frame_carbon_spectra(path)
            for row in rows:
                row["expected_family"] = family
            standard_rows.extend(rows)
            if family == "O":
                o_rows.extend(rows)
            else:
                tp_rows.extend(rows)

    o_spectra = np.asarray([row["spectrum"] for row in o_rows], dtype=np.float64)
    tp_spectra = np.asarray([row["spectrum"] for row in tp_rows], dtype=np.float64)
    o_template = _medoid(o_spectra) if len(o_spectra) else pairwise_cosine_spectrum(ideal_o_vectors()[None])[0]
    tp_template = _medoid(tp_spectra) if len(tp_spectra) else pairwise_cosine_spectrum(ideal_tp_vectors()[None])[0]

    settings = config["topology_confirmation"]
    quantile = float(settings["standard_calibration_quantile"])
    safety = float(settings["standard_calibration_safety_margin"])
    lower = float(settings["minimum_calibrated_template_rms"])
    upper = float(settings["maximum_calibrated_template_rms"])

    def limit(values: np.ndarray, template: np.ndarray, fallback: float) -> float:
        if len(values) >= 3:
            distances = spectrum_rms(values, template)
            return float(np.clip(np.quantile(distances, quantile) + safety, lower, upper))
        return float(fallback)

    o_limit = limit(
        o_spectra, o_template, float(settings["fallback_o_template_rms_max"])
    )
    tp_limit = limit(
        tp_spectra, tp_template, float(settings["fallback_tp_template_rms_max"])
    )
    required = settings["required_standard_families_for_freeze"]
    names = [Path(row["file"]).stem.lower() for row in standard_rows]
    family_present = {
        "epsilon_Fe2C": any(("epsilon" in name or "fe2c" in name) for name in names),
        "theta_Fe3C": any(("theta" in name or "fe3c" in name) for name in names),
        "chi_Fe5C2": any(("chi" in name or "fe5c2" in name) for name in names),
        "Fe7C3": any("fe7c3" in name for name in names),
    }
    standard_complete = all(family_present.get(value, False) for value in required)

    return {
        "q4_tp_candidate_max": float(config["endpoint_core"]["q4_tp_candidate_max"]),
        "q4_o_candidate_min": float(config["endpoint_core"]["q4_o_candidate_min"]),
        "o_template_spectrum": o_template.tolist(),
        "tp_template_spectrum": tp_template.tolist(),
        "o_template_rms_max": o_limit,
        "tp_template_rms_max": tp_limit,
        "minimum_template_margin": float(settings["minimum_template_margin"]),
        "o_calibration_count": int(len(o_spectra)),
        "tp_calibration_count": int(len(tp_spectra)),
        "standard_structure_rows": int(len(standard_rows)),
        "standard_family_present": family_present,
        "standard_calibration_complete": standard_complete,
        "calibration_status": (
            "STANDARD_STRUCTURE_CALIBRATED"
            if standard_complete
            else settings["fallback_status"]
        ),
        "o_o_reference": str(oo.resolve()),
        "tp_o_reference": str(tpo.resolve()),
    }


def classify_core(
    vectors: np.ndarray,
    d6_A: np.ndarray,
    calibration: dict[str, Any],
    maximum_d6_A: float,
) -> dict[str, np.ndarray]:
    values = np.asarray(vectors, dtype=np.float64)
    q4 = q4_from_vectors(values)
    spectrum = pairwise_cosine_spectrum(values)
    o_rms = spectrum_rms(spectrum, np.asarray(calibration["o_template_spectrum"]))
    tp_rms = spectrum_rms(spectrum, np.asarray(calibration["tp_template_spectrum"]))
    margin = np.abs(o_rms - tp_rms)
    label = np.full(q4.shape, LABEL_OTHER, dtype=np.int8)
    valid = np.isfinite(q4) & np.isfinite(d6_A) & (np.asarray(d6_A) <= maximum_d6_A + 1e-12)
    tp = (
        valid
        & (q4 <= float(calibration["q4_tp_candidate_max"]) + 1e-12)
        & (tp_rms <= float(calibration["tp_template_rms_max"]) + 1e-12)
        & (tp_rms + float(calibration["minimum_template_margin"]) <= o_rms + 1e-12)
    )
    o = (
        valid
        & (q4 >= float(calibration["q4_o_candidate_min"]) - 1e-12)
        & (o_rms <= float(calibration["o_template_rms_max"]) + 1e-12)
        & (o_rms + float(calibration["minimum_template_margin"]) <= tp_rms + 1e-12)
    )
    label[tp] = LABEL_TP
    label[o] = LABEL_O
    label[~valid] = LABEL_UNRESOLVED
    return {
        "label": label,
        "q4": q4.astype(np.float32),
        "o_template_rms": o_rms.astype(np.float32),
        "tp_template_rms": tp_rms.astype(np.float32),
        "template_margin": margin.astype(np.float32),
    }


def select_core_from_first_seven(
    first_seven_vectors: np.ndarray,
    first_seven_distances: np.ndarray,
    shell_state: np.ndarray,
    calibration: dict[str, Any],
    maximum_d6_A: float,
) -> dict[str, np.ndarray]:
    vectors = np.asarray(first_seven_vectors, dtype=np.float64)
    distances = np.asarray(first_seven_distances, dtype=np.float64)
    states = np.asarray(shell_state, dtype=np.int8)
    flat_vectors = vectors.reshape((-1, 7, 3))
    flat_distances = distances.reshape((-1, 7))
    flat_states = states.reshape(-1)

    selected_vectors = np.empty((len(flat_vectors), 6, 3), dtype=np.float64)
    selected_ids = np.empty((len(flat_vectors), 6), dtype=np.int8)
    omitted = np.full(len(flat_vectors), 6, dtype=np.uint8)
    selected_label = np.zeros(len(flat_vectors), dtype=np.int8)
    selected_q4 = np.full(len(flat_vectors), np.nan, dtype=np.float32)
    selected_o = np.full(len(flat_vectors), np.nan, dtype=np.float32)
    selected_tp = np.full(len(flat_vectors), np.nan, dtype=np.float32)
    selected_margin = np.full(len(flat_vectors), np.nan, dtype=np.float32)

    for index, (frame_vectors, frame_distances, cn) in enumerate(
        zip(flat_vectors, flat_distances, flat_states)
    ):
        subsets = SUBSETS_7_CHOOSE_6 if cn == 7 else SUBSETS_7_CHOOSE_6[6:7]
        candidates = frame_vectors[subsets]
        d6 = np.max(frame_distances[subsets], axis=1)
        result = classify_core(candidates, d6, calibration, maximum_d6_A)
        labels = result["label"]
        quality = np.minimum(result["o_template_rms"], result["tp_template_rms"]).astype(float)
        confirmed = np.isin(labels, [LABEL_O, LABEL_TP])
        if np.any(confirmed):
            candidate_indices = np.where(confirmed)[0]
            choice = int(candidate_indices[np.argmin(quality[candidate_indices])])
        else:
            choice = int(np.nanargmin(quality)) if np.any(np.isfinite(quality)) else 0
        selected_vectors[index] = candidates[choice]
        selected_ids[index] = subsets[choice]
        omitted[index] = np.uint8(
            [rank for rank in range(7) if rank not in set(subsets[choice].tolist())][0]
        )
        selected_label[index] = int(labels[choice])
        selected_q4[index] = result["q4"][choice]
        selected_o[index] = result["o_template_rms"][choice]
        selected_tp[index] = result["tp_template_rms"][choice]
        selected_margin[index] = result["template_margin"][choice]

    shape = vectors.shape[:-2]
    return {
        "selected_rank_indices": selected_ids.reshape(shape + (6,)),
        "omitted_rank": omitted.reshape(shape),
        "label": selected_label.reshape(shape),
        "q4": selected_q4.reshape(shape),
        "o_template_rms": selected_o.reshape(shape),
        "tp_template_rms": selected_tp.reshape(shape),
        "template_margin": selected_margin.reshape(shape),
    }


def audit_standard_structures(
    structures_dir: Path,
    calibration: dict[str, Any],
    config: dict,
    output_dir: Path,
) -> dict[str, Any]:
    rows: list[dict[str, Any]] = []
    for path in sorted(Path(structures_dir).glob("*.xyz")):
        expected = _expected_family(path.name)
        for row in _frame_carbon_spectra(path):
            spectrum = np.asarray(row.pop("spectrum"))
            o_rms = float(spectrum_rms(spectrum[None], np.asarray(calibration["o_template_spectrum"]))[0])
            tp_rms = float(spectrum_rms(spectrum[None], np.asarray(calibration["tp_template_spectrum"]))[0])
            q4 = float(row["q4"])
            d6 = float(row["d6_A"])
            if d6 > float(config["endpoint_core"]["maximum_sixth_neighbor_distance_A"]):
                observed = "UNRESOLVED"
            elif (
                q4 <= calibration["q4_tp_candidate_max"]
                and tp_rms <= calibration["tp_template_rms_max"]
                and tp_rms + calibration["minimum_template_margin"] <= o_rms
            ):
                observed = "TP"
            elif (
                q4 >= calibration["q4_o_candidate_min"]
                and o_rms <= calibration["o_template_rms_max"]
                and o_rms + calibration["minimum_template_margin"] <= tp_rms
            ):
                observed = "O"
            else:
                observed = "OTHER_6C"
            rows.append({
                **row,
                "expected_family": expected or "UNSPECIFIED",
                "observed_family": observed,
                "o_template_rms": o_rms,
                "tp_template_rms": tp_rms,
                "static_structure_dynamic_gateway_event": False,
                "static_cap_interpretation": "STATIC_PROXIMITY_ONLY",
            })
    table = pd.DataFrame(rows)
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    table.to_csv(output / "standard_structure_calibration_audit.csv", index=False)
    specified = table[table.expected_family != "UNSPECIFIED"] if len(table) else table
    passed = bool(len(specified) and (specified.expected_family == specified.observed_family).all())
    payload = {
        "structures": int(table.file.nunique()) if len(table) else 0,
        "carbon_environments": int(len(table)),
        "specified_environments": int(len(specified)),
        "all_specified_labels_correct": passed,
        "dynamic_gateway_event_from_static_structures": False,
        "output": str(output.resolve()),
    }
    (output / "standard_structure_test.json").write_text(
        json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    return payload
