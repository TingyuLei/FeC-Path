from __future__ import annotations

from collections import Counter
from typing import Any, Iterable

import numpy as np

from .geometry import active_shell_ids, rank_gap_state

GATEWAY_CN = (5, 6, 7)
GATEWAY_NAME = {5: "CN5_FIRST", 6: "CN6_FIRST", 7: "CN7_FIRST"}
DEFAULT_PHYSICALITY_CUTOFFS_A = (2.8, 3.0, 3.2)


def _first_run(mask: np.ndarray, minimum_frames: int = 1) -> tuple[int | None, int]:
    values = np.asarray(mask, dtype=bool)
    i = 0
    while i < len(values):
        if not values[i]:
            i += 1
            continue
        j = i + 1
        while j < len(values) and values[j]:
            j += 1
        n = j - i
        if n >= int(minimum_frames):
            return int(i), int(n)
        i = j
    return None, 0


def _max_run(mask: np.ndarray) -> int:
    values = np.asarray(mask, dtype=bool)
    best = 0
    i = 0
    while i < len(values):
        if not values[i]:
            i += 1
            continue
        j = i + 1
        while j < len(values) and values[j]:
            j += 1
        best = max(best, j - i)
        i = j
    return int(best)


def _compressed_cn_sequence(shell: np.ndarray) -> str:
    values = np.asarray(shell, dtype=np.int8)
    if not len(values):
        return "NO_PATH_FRAMES"
    out: list[str] = []
    i = 0
    while i < len(values):
        state = int(values[i])
        j = i + 1
        while j < len(values) and int(values[j]) == state:
            j += 1
        name = "CN_UNRESOLVED" if state == 0 else f"CN{state}"
        out.append(f"{name}@{i}[{j-i}]")
        i = j
    return ">".join(out)


def _gateway_label_from_shell(shell: np.ndarray, minimum_frames: int = 1) -> str:
    starts: list[tuple[int, int]] = []
    for cn in GATEWAY_CN:
        start, _ = _first_run(np.asarray(shell) == cn, minimum_frames)
        if start is not None:
            starts.append((start, cn))
    if not starts:
        return "NO_CLEAR"
    earliest = min(v[0] for v in starts)
    first = [cn for start, cn in starts if start == earliest]
    return GATEWAY_NAME[first[0]] if len(first) == 1 else "SIMULTANEOUS_MIXED"


def classify_identity(
    active_ids: Iterable[int],
    source_core: Iterable[int],
    source_context: Iterable[int] = (),
) -> dict[str, Any]:
    """Classify Fe-neighbour identity independently from geometric CN.

    The returned family is deliberately orthogonal to CN.  In particular,
    CN6 + all six source-core Fe is valid and is called
    SAME_CORE_REORIENTATION rather than being rejected.
    """
    active = set(map(int, active_ids))
    core = set(map(int, source_core))
    context0 = set(map(int, source_context))
    retained = len(active & core)
    external_ids = sorted(active - core)
    missing_ids = sorted(core - active)
    external = len(external_ids)
    cn = len(active)

    subtype = ""
    if cn == 5:
        if retained == 5 and external == 0:
            family = "FE_LOSS"
        elif retained <= 4 and external >= 1:
            family = "MULTI_EXCHANGE"
        else:
            family = "COMPLEX_IDENTITY"
    elif cn == 6:
        if retained == 6 and external == 0:
            family = "SAME_CORE_REORIENTATION"
        elif retained == 5 and external == 1:
            family = "FE_EXCHANGE"
        elif retained <= 4 and external >= 2:
            family = "MULTI_EXCHANGE"
        else:
            family = "COMPLEX_IDENTITY"
    elif cn == 7:
        if retained == 6 and external == 1:
            # Frozen scientific taxonomy: source-nearest7 context is an
            # identity context only, never a chemical CN definition.  A
            # seventh Fe already present in that context is explicitly
            # separated from a true entry from outside the context.
            ext = external_ids[0]
            context_available = len(context0) >= 7
            if context_available and ext in context0:
                family = "PREEXISTING_SOURCE_TOP7_NEIGHBOR"
                subtype = "EXTERNAL_WITHIN_SOURCE_TOP7_CONTEXT"
            elif context_available:
                family = "FE_ADDITION"
                subtype = "EXTERNAL_OUTSIDE_SOURCE_TOP7_CONTEXT"
            else:
                # Preserve the geometric CN7 result but make no unsupported
                # pre-existing-vs-addition claim when the source-nearest7
                # identity context is unavailable/incomplete.
                family = "COMPLEX_IDENTITY"
                subtype = "SOURCE_TOP7_CONTEXT_UNAVAILABLE"
        elif retained == 5 and external == 2:
            family = "EXCHANGE_PLUS_ADDITION"
            subtype = "TWO_EXTERNAL_RELATIVE_TO_SOURCE_CORE"
        elif retained <= 4 and external >= 3:
            family = "MULTI_EXCHANGE_PLUS_ADDITION"
            subtype = "THREE_OR_MORE_EXTERNAL_RELATIVE_TO_SOURCE_CORE"
        else:
            family = "COMPLEX_IDENTITY"
    else:
        family = "CN_UNRESOLVED_IDENTITY"

    return {
        "identity_family": family,
        "identity_subtype": subtype,
        "active_shell_count": cn,
        "source_core_retained": retained,
        "source_core_missing": 6 - retained if len(core) == 6 else len(missing_ids),
        "external_Fe_count": external,
        "external_Fe_ids": ";".join(map(str, external_ids)),
        "missing_source_core_Fe_ids": ";".join(map(str, missing_ids)),
    }


def _gateway_cn_from_family(family: str) -> int | None:
    for cn, name in GATEWAY_NAME.items():
        if family == name:
            return cn
    return None


def classify_path(
    distances: np.ndarray,
    ranked_ids: np.ndarray,
    source_core: Iterable[int],
    source_context: Iterable[int],
    dt_ps: float,
    config: dict[str, Any],
) -> dict[str, Any]:
    """Layered path classification for FeC-Path integrated mechanism layer.

    Layer 1: event existence is handled elsewhere and does not depend on CN.
    Layer 2: geometric gateway CN is obtained only from the rank-gap shell.
    Layer 3: Fe identity is classified independently from CN. A source-run
             nearest-7 context is used only to distinguish a pre-existing
             seventh neighbour from an Fe arriving from outside that context.
    Layer 4: shell physicality is reported as distance/sensitivity evidence;
             no hard chemical cutoff is imposed here.
    """
    d = np.asarray(distances, dtype=np.float64)
    ids = np.asarray(ranked_ids, dtype=np.int32)
    core = tuple(sorted(map(int, source_core)))
    context0 = tuple(sorted(map(int, source_context)))
    if len(core) != 6:
        return {
            "geometric_gateway_family": "AMBIGUOUS_SOURCE_CORE",
            "geometric_gateway_dominance_robust": False,
            "geometric_gateway_labels_by_dominance": "",
            "geometric_gateway_min_frame_sensitivity": "",
            "geometric_cn_sequence": "NO_CLEAR",
            "path_resolved_fraction": 0.0,
            "gateway_persistence_frames": 0,
            "gateway_persistence_ps": 0.0,
            "identity_family": "AMBIGUOUS_SOURCE_CORE",
            "identity_mode_fraction": 0.0,
            "same_core_reorientation_present": False,
            "fe_exchange_present": False,
            "fe_addition_present": False,
            "external_within_source_top7_context_present": False,
            "external_outside_source_top7_context_present": False,
            "gateway_outer_distance_median_A": np.nan,
            "gateway_next_distance_median_A": np.nan,
            "gateway_shell_gap_median": np.nan,
            "shell_physicality_policy": "AUDIT_ONLY_NO_HARD_CUTOFF",
        }
    if d.ndim != 2 or d.shape[0] == 0 or d.shape[1] < 8:
        return {
            "geometric_gateway_family": "NO_PATH_FRAMES",
            "geometric_gateway_dominance_robust": False,
            "geometric_gateway_labels_by_dominance": "",
            "geometric_gateway_min_frame_sensitivity": "",
            "geometric_cn_sequence": "NO_PATH_FRAMES",
            "path_resolved_fraction": 0.0,
            "gateway_persistence_frames": 0,
            "gateway_persistence_ps": 0.0,
            "identity_family": "NO_PATH_FRAMES",
            "identity_mode_fraction": 0.0,
            "same_core_reorientation_present": False,
            "fe_exchange_present": False,
            "fe_addition_present": False,
            "external_within_source_top7_context_present": False,
            "external_outside_source_top7_context_present": False,
            "gateway_outer_distance_median_A": np.nan,
            "gateway_next_distance_median_A": np.nan,
            "gateway_shell_gap_median": np.nan,
            "shell_physicality_policy": "AUDIT_ONLY_NO_HARD_CUTOFF",
        }

    coordination = config.get("coordination", {})
    mechanism = config.get("mechanism", {})
    dominance_values = [float(x) for x in coordination.get(
        "rank_gap_dominance_sensitivity", [0.005, 0.01, 0.015, 0.02]
    )]
    primary_dominance = float(coordination.get("primary_rank_gap_dominance", 0.01))
    absolute_gap = float(coordination.get("minimum_winning_log_gap", 0.0))
    minimum_frames_values = [int(x) for x in mechanism.get(
        "gateway_minimum_frame_sensitivity", coordination.get("gateway_minimum_frame_sensitivity", [1, 2, 3])
    )]
    cutoffs = tuple(float(x) for x in mechanism.get(
        "shell_physicality_cutoff_sensitivity_A", DEFAULT_PHYSICALITY_CUTOFFS_A
    ))

    labels: dict[str, str] = {}
    primary_shell: np.ndarray | None = None
    primary_dominance_values: np.ndarray | None = None
    primary_gaps: np.ndarray | None = None
    for dominance in dominance_values:
        shell, shell_dom, gaps = rank_gap_state(
            d,
            dominance_threshold=dominance,
            absolute_gap_threshold=absolute_gap,
        )
        labels[f"d={dominance:.3f}"] = _gateway_label_from_shell(shell, 1)
        if abs(dominance - primary_dominance) < 1e-12:
            primary_shell = shell
            primary_dominance_values = shell_dom
            primary_gaps = gaps

    if primary_shell is None:
        primary_shell, primary_dominance_values, primary_gaps = rank_gap_state(
            d,
            dominance_threshold=primary_dominance,
            absolute_gap_threshold=absolute_gap,
        )
        labels[f"d={primary_dominance:.3f}"] = _gateway_label_from_shell(primary_shell, 1)

    primary_key = f"d={primary_dominance:.3f}"
    primary = labels.get(primary_key, "NO_CLEAR")
    dominance_robust = primary in GATEWAY_NAME.values() and len(set(labels.values())) == 1
    min_frame_labels = {
        f"frames={n}": _gateway_label_from_shell(primary_shell, n)
        for n in minimum_frames_values
    }

    gateway_cn = _gateway_cn_from_family(primary)
    gateway_start = None
    gateway_len = 0
    if gateway_cn is not None:
        gateway_start, gateway_len = _first_run(primary_shell == gateway_cn, 1)

    identity_rows: list[dict[str, Any]] = []
    all_identity_rows: list[dict[str, Any]] = []
    for i, cn in enumerate(primary_shell.astype(int)):
        if cn not in GATEWAY_CN:
            continue
        active = active_shell_ids(ids[i, :8], cn, 0)
        ident = classify_identity(active, core, context0)
        ident["frame_offset"] = i
        ident["cn"] = cn
        all_identity_rows.append(ident)
        if gateway_cn == cn and gateway_start is not None and gateway_start <= i < gateway_start + gateway_len:
            identity_rows.append(ident)

    if identity_rows:
        counts = Counter(row["identity_family"] for row in identity_rows)
        # Do not hide a gateway run that contains both a pre-existing source
        # nearest-7 neighbour and a true outside-context Fe addition behind a
        # simple modal family.  That distinction was the semantic blocker
        # identified during mechanism validation.
        if (
            counts.get("PREEXISTING_SOURCE_TOP7_NEIGHBOR", 0) > 0
            and counts.get("FE_ADDITION", 0) > 0
        ):
            identity_family = "MIXED_PREEXISTING_AND_FE_ADDITION"
            identity_count = (
                counts["PREEXISTING_SOURCE_TOP7_NEIGHBOR"]
                + counts["FE_ADDITION"]
            )
        else:
            identity_family, identity_count = counts.most_common(1)[0]
        identity_fraction = identity_count / len(identity_rows)
    else:
        counts = Counter()
        identity_family, identity_fraction = "NO_CLEAR", 0.0

    def present(name: str) -> bool:
        return any(row["identity_family"] == name for row in all_identity_rows)

    physical: dict[str, Any] = {
        "gateway_outer_distance_median_A": np.nan,
        "gateway_next_distance_median_A": np.nan,
        "gateway_shell_gap_median": np.nan,
    }
    for cutoff in cutoffs:
        key = str(cutoff).replace(".", "p")
        physical[f"gateway_outer_distance_le_{key}A_fraction"] = np.nan

    if gateway_cn is not None and gateway_start is not None and gateway_len > 0:
        sl = slice(gateway_start, gateway_start + gateway_len)
        outer = d[sl, gateway_cn - 1]
        nxt = d[sl, gateway_cn]
        gap = np.log(np.maximum(nxt, 1e-12) / np.maximum(outer, 1e-12))
        physical["gateway_outer_distance_median_A"] = float(np.nanmedian(outer))
        physical["gateway_next_distance_median_A"] = float(np.nanmedian(nxt))
        physical["gateway_shell_gap_median"] = float(np.nanmedian(gap))
        for cutoff in cutoffs:
            key = str(cutoff).replace(".", "p")
            physical[f"gateway_outer_distance_le_{key}A_fraction"] = float(np.mean(outer <= cutoff + 1e-12))

    return {
        "geometric_gateway_family": primary,
        "geometric_gateway_dominance_robust": bool(dominance_robust),
        "geometric_gateway_labels_by_dominance": ";".join(f"{k}:{v}" for k, v in labels.items()),
        "geometric_gateway_min_frame_sensitivity": ";".join(f"{k}:{v}" for k, v in min_frame_labels.items()),
        "geometric_cn_sequence": _compressed_cn_sequence(primary_shell),
        "path_resolved_fraction": float(np.mean(primary_shell != 0)),
        "gateway_persistence_frames": int(gateway_len),
        "gateway_persistence_ps": float(gateway_len * float(dt_ps)),
        "identity_family": identity_family,
        "identity_mode_fraction": float(identity_fraction),
        "same_core_reorientation_present": present("SAME_CORE_REORIENTATION"),
        "fe_exchange_present": present("FE_EXCHANGE"),
        "fe_addition_present": present("FE_ADDITION"),
        "external_within_source_top7_context_present": any(
            row.get("identity_subtype") == "EXTERNAL_WITHIN_SOURCE_TOP7_CONTEXT"
            for row in all_identity_rows
        ),
        "external_outside_source_top7_context_present": any(
            row.get("identity_subtype") == "EXTERNAL_OUTSIDE_SOURCE_TOP7_CONTEXT"
            for row in all_identity_rows
        ),
        "preexisting_source_top7_fraction_in_gateway_run": (
            float(counts.get("PREEXISTING_SOURCE_TOP7_NEIGHBOR", 0) / len(identity_rows))
            if identity_rows else 0.0
        ),
        "true_fe_addition_fraction_in_gateway_run": (
            float(counts.get("FE_ADDITION", 0) / len(identity_rows))
            if identity_rows else 0.0
        ),
        "identity_taxonomy": "PREEXISTING_SOURCE_TOP7_SEPARATED_FROM_TRUE_ADDITION",
        "shell_physicality_policy": "AUDIT_ONLY_NO_HARD_CUTOFF",
        **physical,
    }
