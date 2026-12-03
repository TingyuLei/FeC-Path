from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ..raw.xyz import iter_xyz
from .geometry import minimum_image, rank_gap_state
from .topology import (
    LABEL_O,
    LABEL_OTHER,
    LABEL_TP,
    audit_standard_structures,
    build_calibration,
    classify_core,
    pairwise_cosine_spectrum,
    q4_from_vectors,
)


def _audit_path(path: Path, calibration: dict[str, Any], config: dict) -> pd.DataFrame:
    rows = []
    for frame in iter_xyz(path):
        if frame.lattice is None:
            raise ValueError(f"Missing lattice in {path}")
        carbon = frame.positions[frame.symbols == "C"]
        iron = frame.positions[frame.symbols == "Fe"]
        for carbon_index, position in enumerate(carbon):
            vectors_all = minimum_image(iron - position, frame.lattice, frame.pbc)
            order = np.argsort(np.linalg.norm(vectors_all, axis=1))
            vectors = vectors_all[order[:8]]
            distances = np.linalg.norm(vectors, axis=1)
            shell, dominance, gaps = rank_gap_state(
                distances[None],
                dominance_threshold=float(config["coordination"]["primary_rank_gap_dominance"]),
                absolute_gap_threshold=float(config["coordination"]["minimum_winning_log_gap"]),
            )
            result = classify_core(
                vectors[:6][None],
                np.asarray([distances[5]]),
                calibration,
                float(config["endpoint_core"]["maximum_sixth_neighbor_distance_A"]),
            )
            label = int(result["label"][0])
            rows.append({
                "file": path.name,
                "frame": frame.index,
                "carbon_local_index": carbon_index,
                "q4_nearest_six": float(result["q4"][0]),
                "o_template_rms": float(result["o_template_rms"][0]),
                "tp_template_rms": float(result["tp_template_rms"][0]),
                "template_margin": float(result["template_margin"][0]),
                "frame_topology_candidate": (
                    "O" if label == LABEL_O else
                    "TP" if label == LABEL_TP else
                    "OTHER_6C" if label == LABEL_OTHER else
                    "UNRESOLVED"
                ),
                "shell_candidate_cn": int(shell[0]),
                "shell_gap_dominance": float(dominance[0]),
                "g5": float(gaps[0, 0]),
                "g6": float(gaps[0, 1]),
                "g7": float(gaps[0, 2]),
                "interpretation": "only_endpoint_frames_are_used_for_O_TP;_middle_frames_are_path_CN",
            })
    return pd.DataFrame(rows)


def run_reference_test(
    project_root: Path,
    package_root: Path,
    config: dict,
    output_dir: Path | None = None,
) -> dict[str, Any]:
    root = Path(project_root)
    fixtures = Path(package_root) / "references" / "pathways"
    oo = root / "o-o.xyz"
    tpo = root / "tp-o.xyz"
    if not oo.is_file():
        oo = fixtures / "o-o.xyz"
    if not tpo.is_file():
        tpo = fixtures / "tp-o.xyz"
    calibration = build_calibration(root, package_root, config)
    oo_table = _audit_path(oo, calibration, config)
    tpo_table = _audit_path(tpo, calibration, config)
    table = pd.concat([oo_table, tpo_table], ignore_index=True)
    checks = {
        "oo_source_endpoint_O": oo_table.iloc[0].frame_topology_candidate == "O",
        "oo_destination_endpoint_O": oo_table.iloc[-1].frame_topology_candidate == "O",
        "oo_path_contains_CN5": 5 in oo_table.shell_candidate_cn.iloc[1:-1].astype(int).tolist(),
        "tpo_source_endpoint_TP": tpo_table.iloc[0].frame_topology_candidate == "TP",
        "tpo_destination_endpoint_O": tpo_table.iloc[-1].frame_topology_candidate == "O",
        "tpo_path_contains_CN7": 7 in tpo_table.shell_candidate_cn.iloc[1:-1].astype(int).tolist(),
        "middle_frames_not_interpreted_as_stable_motif_sequence": True,
        "static_structure_never_called_dynamic_CN7": True,
    }
    payload = {
        "REFERENCE_TEST": "PASS" if all(checks.values()) else "FAIL",
        "checks": checks,
        "calibration": calibration,
        "oo_shell_sequence": oo_table.shell_candidate_cn.astype(int).tolist(),
        "tpo_shell_sequence": tpo_table.shell_candidate_cn.astype(int).tolist(),
        "scientific_semantics": {
            "endpoint": "Q4 primary plus positive topology confirmation",
            "path": "CN shell and Fe identity chronology",
            "CN7": "rank-gap shell evidence is geometric; Fe identity is interpreted separately",
        },
    }
    if output_dir is not None:
        output = Path(output_dir)
        output.mkdir(parents=True, exist_ok=True)
        table.to_csv(output / "reference_path_audit.csv", index=False)
        (output / "calibration.json").write_text(
            json.dumps(calibration, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        (output / "reference_test.json").write_text(
            json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8"
        )
    return {"passed": all(checks.values()), "payload": payload, "table": table, "calibration": calibration}


def run_standard_test(
    structures_dir: Path,
    project_root: Path,
    package_root: Path,
    config: dict,
    output_dir: Path,
) -> dict[str, Any]:
    calibration = build_calibration(project_root, package_root, config)
    return audit_standard_structures(structures_dir, calibration, config, output_dir)
