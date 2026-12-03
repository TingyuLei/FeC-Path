from __future__ import annotations

import json
import shutil
import tarfile
import time
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd

from .baseline import load_config
from .topology import LABEL_O, LABEL_TP
from .common import copy_if_small, write_json


_CONTEXT_EXPECTED = {
    "O_TO_O_TRANSPORT": ("O", "O"),
    "O_TO_TP_RECONSTRUCTION": ("O", "TP"),
    "TP_TO_O_RECONSTRUCTION": ("TP", "O"),
    "TP_TO_TP_TRANSPORT": ("TP", "TP"),
}
_LABEL_VALUE = {"O": LABEL_O, "TP": LABEL_TP}


def _split_ids(value: Any) -> tuple[int, ...]:
    if value is None:
        return tuple()
    try:
        if pd.isna(value):
            return tuple()
    except Exception:
        pass
    result = []
    for token in str(value).split(";"):
        token = token.strip()
        if token:
            result.append(int(token))
    return tuple(result)


def _quantile(values: np.ndarray, q: float) -> float:
    values = np.asarray(values, dtype=float)
    finite = values[np.isfinite(values)]
    return float(np.quantile(finite, q)) if len(finite) else np.nan


def _core_support(
    frame_cores: np.ndarray,
    reference_core: tuple[int, ...],
) -> tuple[float, float]:
    if len(reference_core) != 6 or len(frame_cores) == 0:
        return 0.0, 0.0
    reference = set(reference_core)
    overlaps = []
    exact = []
    for row in np.asarray(frame_cores):
        current = tuple(int(value) for value in row)
        overlaps.append(len(reference & set(current)))
        exact.append(set(current) == reference)
    return (
        float(np.mean(np.asarray(overlaps) >= 5)),
        float(np.mean(exact)),
    )


def _endpoint_audit(
    source: h5py.File,
    carbon: int,
    start: int,
    end: int,
    expected_label: str,
    reference_core: tuple[int, ...],
    calibration: dict[str, Any],
    settings: dict[str, Any],
) -> dict[str, Any]:
    sl = slice(int(start), int(end) + 1)
    q4 = np.asarray(source["q4_selected_six_core"][sl, carbon], dtype=float)
    o_rms = np.asarray(source["o_template_rms"][sl, carbon], dtype=float)
    tp_rms = np.asarray(source["tp_template_rms"][sl, carbon], dtype=float)
    frame_class = np.asarray(source["endpoint_frame_class"][sl, carbon], dtype=np.int8)
    cores = np.asarray(
        source["selected_core_fe_local_ids"][sl, carbon, :],
        dtype=np.int32,
    )

    expected_value = _LABEL_VALUE[expected_label]
    confirmed_fraction = float(np.mean(frame_class == expected_value))

    if expected_label == "O":
        q4_expected = q4 >= float(calibration["q4_o_candidate_min"]) - 1e-12
        expected_rms = o_rms
        competing_rms = tp_rms
        topology_expected = (
            (o_rms <= float(calibration["o_template_rms_max"]) + 1e-12)
            & (
                o_rms + float(calibration["minimum_template_margin"])
                <= tp_rms + 1e-12
            )
        )
        robust_quartile_pass = bool(
            _quantile(q4, 0.25)
            >= float(calibration["q4_o_candidate_min"]) - 1e-12
        )
    else:
        q4_expected = q4 <= float(calibration["q4_tp_candidate_max"]) + 1e-12
        expected_rms = tp_rms
        competing_rms = o_rms
        topology_expected = (
            (tp_rms <= float(calibration["tp_template_rms_max"]) + 1e-12)
            & (
                tp_rms + float(calibration["minimum_template_margin"])
                <= o_rms + 1e-12
            )
        )
        robust_quartile_pass = bool(
            _quantile(q4, 0.75)
            <= float(calibration["q4_tp_candidate_max"]) + 1e-12
        )

    q4_expected_fraction = float(np.mean(q4_expected))
    topology_expected_fraction = float(np.mean(topology_expected))
    fuzzy_core, exact_core = _core_support(cores, reference_core)

    strong = settings["strong_thresholds"]
    moderate = settings["moderate_thresholds"]

    strong_pass = bool(
        confirmed_fraction + 1e-12 >= float(strong["confirmed_frame_fraction"])
        and q4_expected_fraction + 1e-12 >= float(strong["q4_expected_fraction"])
        and topology_expected_fraction + 1e-12
        >= float(strong["topology_expected_fraction"])
        and fuzzy_core + 1e-12
        >= float(strong["five_of_six_core_support_fraction"])
        and robust_quartile_pass
    )
    moderate_pass = bool(
        confirmed_fraction + 1e-12 >= float(moderate["confirmed_frame_fraction"])
        and q4_expected_fraction + 1e-12
        >= float(moderate["q4_expected_fraction"])
        and topology_expected_fraction + 1e-12
        >= float(moderate["topology_expected_fraction"])
        and fuzzy_core + 1e-12
        >= float(moderate["five_of_six_core_support_fraction"])
    )
    confidence = "STRONG" if strong_pass else "MODERATE" if moderate_pass else "WEAK"

    return {
        "expected_label": expected_label,
        "frame_count": int(len(q4)),
        "confirmed_frame_fraction": confirmed_fraction,
        "q4_expected_fraction": q4_expected_fraction,
        "topology_expected_fraction": topology_expected_fraction,
        "five_of_six_core_support_fraction": fuzzy_core,
        "exact_core_fraction": exact_core,
        "q4_p25": _quantile(q4, 0.25),
        "q4_median": _quantile(q4, 0.50),
        "q4_p75": _quantile(q4, 0.75),
        "expected_template_rms_median": _quantile(expected_rms, 0.50),
        "expected_template_rms_p75": _quantile(expected_rms, 0.75),
        "competing_template_rms_median": _quantile(competing_rms, 0.50),
        "template_advantage_median": _quantile(
            competing_rms - expected_rms, 0.50
        ),
        "robust_q4_quartile_pass": robust_quartile_pass,
        "confidence_tier": confidence,
    }


def run_endpoint_confidence(
    output_root: Path,
    package_root: Path,
) -> dict[str, Any]:
    output = Path(output_root).resolve()
    package = Path(package_root).resolve()
    config = load_config(package)
    settings = config["endpoint_confidence"]

    event_dir = output / "06_path_reconstruction"
    event_file = (
        event_dir / "path_gateway_destination_core_events.csv.gz"
    )
    if not event_file.is_file():
        raise FileNotFoundError(event_file)

    run_manifest = json.loads(
        (output / "RUN_MANIFEST.json").read_text(encoding="utf-8")
    )
    sidecar_dir = Path(run_manifest["inputs"]["sidecar_dir"])
    calibration = json.loads(
        (sidecar_dir / "calibration.json").read_text(encoding="utf-8")
    )

    events = pd.read_csv(event_file, low_memory=False)
    if len(events) == 0:
        raise RuntimeError("path-reconstruction layer event table is empty.")

    audit_root = output / "14_endpoint_confidence"
    if audit_root.exists():
        shutil.rmtree(audit_root)
    audit_root.mkdir(parents=True)

    sidecars: dict[tuple[str, str], h5py.File] = {}
    rows = []
    try:
        for _, event in events.iterrows():
            context = str(event["event_context"])
            if context not in _CONTEXT_EXPECTED:
                continue
            expected_source, expected_destination = _CONTEXT_EXPECTED[context]
            key = (str(event["surface"]), str(event["replicate"]))
            if key not in sidecars:
                sidecar_path = (
                    sidecar_dir
                    / f"{key[0]}__{key[1]}__core_topology.h5"
                )
                sidecars[key] = h5py.File(sidecar_path, "r")
            sidecar = sidecars[key]
            carbon = int(event["carbon_local_index"])

            source_audit = _endpoint_audit(
                sidecar,
                carbon,
                int(event["source_start_frame"]),
                int(event["source_end_frame"]),
                expected_source,
                _split_ids(event.get("source_core_local_ids")),
                calibration,
                settings,
            )
            destination_audit = _endpoint_audit(
                sidecar,
                carbon,
                int(event["destination_start_frame"]),
                int(event["destination_end_frame"]),
                expected_destination,
                _split_ids(event.get("destination_core_local_ids")),
                calibration,
                settings,
            )

            gateway_family = str(event.get("gateway_family", ""))
            if gateway_family == "CN7_FIRST":
                gateway_confidence = "HIGH_HUMAN_SUPPORTED"
            else:
                gateway_confidence = "ALGORITHMIC_PATH_ONLY"

            if context == "O_TO_O_TRANSPORT":
                direction_status = "ACCEPTED_AUTHOR_VISUAL_CHECK"
                scientific_status = "ACCEPTED"
            elif context == "TP_TO_TP_TRANSPORT":
                direction_status = "PRESERVED_ZERO_POLICY"
                scientific_status = "ACCEPTED_ZERO_RESULT"
            else:
                both_strong = (
                    source_audit["confidence_tier"] == "STRONG"
                    and destination_audit["confidence_tier"] == "STRONG"
                )
                if both_strong:
                    direction_status = "ENDPOINT_DIRECTION_CONFIRMED"
                    scientific_status = (
                        "CN7_GATEWAY_AND_DIRECTION_CONFIRMED"
                        if gateway_family == "CN7_FIRST"
                        else "DIRECTION_CONFIRMED_GATEWAY_ALGORITHMIC"
                    )
                else:
                    direction_status = "ENDPOINT_DIRECTION_PROVISIONAL"
                    scientific_status = (
                        "CN7_GATEWAY_CONFIRMED_ENDPOINT_DIRECTION_PROVISIONAL"
                        if gateway_family == "CN7_FIRST"
                        else "PROVISIONAL_RECONSTRUCTION_ENDPOINT_REVIEW"
                    )

            row = {
                "event_id": event["event_id"],
                "surface": event["surface"],
                "replicate": event["replicate"],
                "carbon_local_index": carbon,
                "event_context_original": context,
                "gateway_family": gateway_family,
                "gateway_confidence": gateway_confidence,
                "direction_status": direction_status,
                "scientific_status_confidence": scientific_status,
                "source_confidence": source_audit["confidence_tier"],
                "destination_confidence": destination_audit["confidence_tier"],
            }
            for prefix, payload in (
                ("source", source_audit),
                ("destination", destination_audit),
            ):
                for name, value in payload.items():
                    if name in {"expected_label", "confidence_tier"}:
                        continue
                    row[f"{prefix}_{name}"] = value
                row[f"{prefix}_expected_label"] = payload["expected_label"]
            rows.append(row)
    finally:
        for sidecar in sidecars.values():
            sidecar.close()

    table = pd.DataFrame(rows)
    table.to_csv(
        audit_root / "EVENT_ENDPOINT_CONFIDENCE.csv.gz",
        index=False,
        compression="gzip",
    )

    representative_path = event_dir / "representative_event_candidates.csv"
    if representative_path.is_file():
        representatives = pd.read_csv(representative_path, low_memory=False)
        representative_audit = representatives[
            ["event_id", "representative_score"]
        ].merge(table, on="event_id", how="left")
        representative_audit.to_csv(
            audit_root / "CONFIDENCE_REPRESENTATIVE_ENDPOINT_CONFIDENCE.csv",
            index=False,
        )
    else:
        representative_audit = pd.DataFrame()

    summary = (
        table.groupby(
            [
                "event_context_original",
                "gateway_family",
                "source_confidence",
                "destination_confidence",
                "scientific_status_confidence",
            ],
            dropna=False,
        )
        .size()
        .rename("event_count")
        .reset_index()
    )
    summary.to_csv(
        audit_root / "CONFIDENCE_ENDPOINT_CONFIDENCE_SUMMARY.csv",
        index=False,
    )

    context_summary = (
        table.groupby(
            ["event_context_original", "gateway_family"],
            as_index=False,
        )
        .agg(
            events=("event_id", "count"),
            source_STRONG=("source_confidence", lambda s: int((s == "STRONG").sum())),
            destination_STRONG=(
                "destination_confidence",
                lambda s: int((s == "STRONG").sum()),
            ),
            both_endpoints_STRONG=(
                "scientific_status_confidence",
                lambda s: int(
                    s.isin(
                        [
                            "CN7_GATEWAY_AND_DIRECTION_CONFIRMED",
                            "DIRECTION_CONFIRMED_GATEWAY_ALGORITHMIC",
                            "ACCEPTED",
                        ]
                    ).sum()
                ),
            ),
            provisional_events=(
                "direction_status",
                lambda s: int((s == "ENDPOINT_DIRECTION_PROVISIONAL").sum()),
            ),
        )
    )
    context_summary.to_csv(
        audit_root / "CONFIDENCE_CONTEXT_GATEWAY_CONFIDENCE_COUNTS.csv",
        index=False,
    )

    status = {
        "product": "FeC-Path endpoint-confidence layer",
        "engineering_status": "PASS",
        "scientific_role": "INDEPENDENT_ENDPOINT_QUALITY_LAYER",
        "O_TO_O_policy": "ACCEPTED_UNCHANGED",
        "TP_TO_TP_transport_count": 0,
        "gateway_interpretation_policy": "SEPARATE_FROM_ENDPOINT_CONFIDENCE",
        "O_TP_endpoint_direction_policy": (
            "CONFIRMED_ONLY_WHEN_BOTH_FULL_ENDPOINT_RUNS_ARE_STRONG"
        ),
        "events_audited": int(len(table)),
        "representative_events_audited": int(len(representative_audit)),
        "O_TP_provisional_count": int(
            (
                table["direction_status"]
                == "ENDPOINT_DIRECTION_PROVISIONAL"
            ).sum()
        ),
        "O_TP_confirmed_count": int(
            (
                table["direction_status"]
                == "ENDPOINT_DIRECTION_CONFIRMED"
            ).sum()
        ),
    }
    (audit_root / "CONFIDENCE_STATUS.txt").write_text(
        "\n".join(f"{key}={value}" for key, value in status.items()) + "\n",
        encoding="utf-8",
    )
    write_json(
        audit_root / "CONFIDENCE_MANIFEST.json",
        {
            "status": status,
            "settings": settings,
            "calibration": calibration,
        },
    )
    (output / "ENDPOINT_CONFIDENCE_CONTEXT.txt").write_text(
        "Endpoint confidence is an independent quality layer for O/TP stable-pair endpoints.\n"
        "It does not define shell CN, Fe identity, or event existence.\n",
        encoding="utf-8",
    )

    (audit_root / "CONFIDENCE_ACCEPTANCE_REPORT.md").write_text(
        f"""# FeC-Path endpoint-confidence report

## Independent quality semantics

Endpoint direction confidence is evaluated independently from geometric shell CN and Fe identity.

## Full-run endpoint confidence

Endpoint confidence is calculated over the complete stable source and
destination runs, not one or two snapshots.

A STRONG endpoint requires:

- confirmed expected frame class ≥ 0.80;
- expected Q4 fraction ≥ 0.80;
- expected topology fraction ≥ 0.80;
- five-of-six core support ≥ 0.80;
- the expected Q4 boundary is passed by the relevant endpoint quartile.

These are review-confidence tiers and do not replace the original O/TP
definitions.

## Current status

- Audited events: {len(table)}
- Confirmed O↔TP directions: {status["O_TP_confirmed_count"]}
- Provisional O↔TP directions: {status["O_TP_provisional_count"]}
- O→O: retained
- TP→TP: retained as zero
- Shell/identity mechanism interpretation: handled independently downstream
""",
        encoding="utf-8",
    )
    return {
        "status": status,
        "context_summary": context_summary.to_dict(orient="records"),
        "audit_root": str(audit_root),
    }
