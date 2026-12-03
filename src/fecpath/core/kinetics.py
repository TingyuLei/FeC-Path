from __future__ import annotations

import concurrent.futures as cf
import json
import math
import traceback
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd

from .common import CASES, SURFACES, bootstrap_ci, surface_pairwise_tests, t_interval


def _first_sustained_indices(mask: np.ndarray, minimum_frames: int) -> np.ndarray:
    mask = np.asarray(mask, dtype=np.int8)
    if mask.ndim != 2:
        raise ValueError("mask must have shape (time, carbon)")
    n_time, n_carbon = mask.shape
    minimum_frames = max(1, int(minimum_frames))
    if minimum_frames > n_time:
        return np.full(n_carbon, -1, dtype=np.int32)
    cumsum = np.vstack([np.zeros((1, n_carbon), dtype=np.int32), np.cumsum(mask, axis=0, dtype=np.int32)])
    window = cumsum[minimum_frames:] - cumsum[:-minimum_frames]
    qualifies = window == minimum_frames
    found = qualifies.any(axis=0)
    indices = np.argmax(qualifies, axis=0).astype(np.int32)
    indices[~found] = -1
    return indices


def _first_sustained_1d(mask: np.ndarray, minimum_frames: int, start: int = 0) -> int:
    values = np.asarray(mask, dtype=bool)
    run = 0
    for index in range(max(0, int(start)), len(values)):
        run = run + 1 if values[index] else 0
        if run >= minimum_frames:
            return index - minimum_frames + 1
    return -1


def _km_table(observed_times: np.ndarray, events: np.ndarray, tau: float) -> pd.DataFrame:
    times = np.asarray(observed_times, float)
    flags = np.asarray(events, bool)
    event_times = np.unique(times[flags])
    survival = 1.0
    rows = [{"time_ps": 0.0, "survival": 1.0, "cumulative_incidence": 0.0, "n_risk": int(len(times)), "n_event": 0}]
    for time in event_times:
        at_risk = int(np.sum(times >= time - 1e-12))
        n_event = int(np.sum(flags & np.isclose(times, time, atol=1e-12)))
        if at_risk > 0:
            survival *= 1.0 - n_event / at_risk
        rows.append(
            {
                "time_ps": float(time),
                "survival": float(survival),
                "cumulative_incidence": float(1.0 - survival),
                "n_risk": at_risk,
                "n_event": n_event,
            }
        )
    if not rows or rows[-1]["time_ps"] < tau:
        rows.append(
            {
                "time_ps": float(tau),
                "survival": float(survival),
                "cumulative_incidence": float(1.0 - survival),
                "n_risk": int(np.sum(times >= tau - 1e-12)),
                "n_event": 0,
            }
        )
    return pd.DataFrame(rows)


def _median_first_passage(observed_times: np.ndarray, events: np.ndarray) -> float:
    times = np.asarray(observed_times, float)
    flags = np.asarray(events, bool)
    if np.sum(flags) < math.ceil(0.5 * len(flags)):
        return float("nan")
    ordered = np.sort(times[flags])
    target = math.ceil(0.5 * len(flags)) - 1
    return float(ordered[target]) if 0 <= target < len(ordered) else float("nan")


def _nearest_indices(time_ps: np.ndarray, requested: np.ndarray) -> np.ndarray:
    indices = np.searchsorted(time_ps, requested)
    indices = np.clip(indices, 0, len(time_ps) - 1)
    left = np.maximum(indices - 1, 0)
    choose_left = np.abs(time_ps[left] - requested) < np.abs(time_ps[indices] - requested)
    indices[choose_left] = left[choose_left]
    return indices.astype(np.int32)


def _worker(task: dict[str, Any]) -> dict[str, Any]:
    try:
        descriptor = Path(task["descriptor"])
        output = Path(task["output"])
        output.mkdir(parents=True, exist_ok=True)
        surface = task["surface"]
        replicate = task["replicate"]
        config = task["config"]
        thresholds = [float(value) for value in config["kinetics"]["threshold_layers"]]
        primary = float(config["kinetics"]["primary_threshold_layers"])
        sustained_ps = float(config["kinetics"]["sustained_ps"])
        time_stride_ps = float(config["kinetics"]["time_stride_ps"])
        depth_min, depth_max, depth_step = [float(x) for x in config["kinetics"]["depth_histogram_layers"]]
        depth_edges = np.arange(depth_min, depth_max + depth_step * 0.5, depth_step)

        with h5py.File(descriptor, "r") as h5:
            if not bool(h5.attrs.get("complete", False)):
                raise ValueError(f"descriptor is incomplete: {descriptor}")
            time_ps = np.asarray(h5["time_ps"][:], dtype=float)
            depth = np.asarray(h5["depth_layers"][:], dtype=np.float32)
            n_time, n_carbon = depth.shape
            if time_ps.ndim != 1 or len(time_ps) != n_time:
                raise ValueError("time_ps/depth_layers shape mismatch")
            dt = float(np.median(np.diff(time_ps))) if len(time_ps) > 1 else 0.01
            minimum_frames = max(1, int(round(sustained_ps / max(dt, 1e-12))))
            duration_ps = float(time_ps[-1] - time_ps[0]) if len(time_ps) > 1 else 0.0

            requested = np.arange(float(time_ps[0]), float(time_ps[-1]) + time_stride_ps * 0.5, time_stride_ps)
            sample_indices = np.unique(_nearest_indices(time_ps, requested))
            sample_times = time_ps[sample_indices]

            time_rows: list[dict] = []
            fp_rows: list[dict] = []
            fp_summary_rows: list[dict] = []
            primary_carbon_rows: list[dict] = []
            first_by_threshold: dict[float, np.ndarray] = {}

            for threshold in thresholds:
                mask = np.isfinite(depth) & (depth >= threshold)
                first_index = _first_sustained_indices(mask, minimum_frames)
                first_by_threshold[threshold] = first_index
                event = first_index >= 0
                observed = np.where(event, time_ps[np.maximum(first_index, 0)] - time_ps[0], duration_ps)
                rmst = float(np.mean(observed))
                median = _median_first_passage(observed, event)
                for carbon in range(n_carbon):
                    fp_rows.append(
                        {
                            "surface": surface,
                            "replicate": replicate,
                            "carbon_local_index": carbon,
                            "threshold_layers": threshold,
                            "first_passage_time_ps": float(observed[carbon]),
                            "first_passage_observed": bool(event[carbon]),
                            "first_passage_frame": int(first_index[carbon]),
                            "sustained_ps": sustained_ps,
                            "time_interpretation": "biased_GS_NMD_protocol_time_not_experimental_real_time",
                        }
                    )
                fp_summary_rows.append(
                    {
                        "surface": surface,
                        "replicate": replicate,
                        "threshold_layers": threshold,
                        "n_carbons": n_carbon,
                        "n_first_passage": int(event.sum()),
                        "censored_fraction": float(1.0 - event.mean()),
                        "rmst_ps": rmst,
                        "median_first_passage_ps": median,
                        "duration_ps": duration_ps,
                        "sustained_ps": sustained_ps,
                    }
                )
                for index, time in zip(sample_indices, sample_times):
                    direct_fraction = float(np.mean(mask[index]))
                    ever_fraction = float(np.mean(event & (first_index <= index)))
                    time_rows.append(
                        {
                            "surface": surface,
                            "replicate": replicate,
                            "time_ps": float(time),
                            "threshold_layers": threshold,
                            "current_penetration_fraction": direct_fraction,
                            "ever_sustained_penetration_fraction": ever_fraction,
                            "km_survival": 1.0 - ever_fraction,
                            "km_cumulative_incidence": ever_fraction,
                            "sustained_ps": sustained_ps,
                        }
                    )

            primary_index = first_by_threshold[primary]
            primary_mask = np.isfinite(depth) & (depth >= primary)
            primary_event = primary_index >= 0
            for carbon in range(n_carbon):
                first = int(primary_index[carbon])
                returned = False
                reciprocated = False
                return_frame = -1
                second_entry_frame = -1
                if first >= 0:
                    search_start = min(n_time, first + minimum_frames)
                    return_frame = _first_sustained_1d(~primary_mask[:, carbon], minimum_frames, search_start)
                    if return_frame >= 0:
                        returned = True
                        second_entry_frame = _first_sustained_1d(
                            primary_mask[:, carbon], minimum_frames, return_frame + minimum_frames
                        )
                        reciprocated = second_entry_frame >= 0
                primary_carbon_rows.append(
                    {
                        "surface": surface,
                        "replicate": replicate,
                        "carbon_local_index": carbon,
                        "threshold_layers": primary,
                        "first_passage_observed": bool(primary_event[carbon]),
                        "first_passage_frame": first,
                        "first_passage_time_ps": float(time_ps[first] - time_ps[0]) if first >= 0 else duration_ps,
                        "returned_after_first_passage": returned,
                        "return_frame": return_frame,
                        "return_time_ps": float(time_ps[return_frame] - time_ps[0]) if return_frame >= 0 else np.nan,
                        "reciprocated_after_return": reciprocated,
                        "second_entry_frame": second_entry_frame,
                        "second_entry_time_ps": float(time_ps[second_entry_frame] - time_ps[0]) if second_entry_frame >= 0 else np.nan,
                        "final_depth_layers": float(depth[-1, carbon]),
                        "maximum_depth_layers": float(np.nanmax(depth[:, carbon])),
                    }
                )

            # Depth histogram on the common sampled grid.
            #
            # baseline deliberately does not read or aggregate the inherited
            # geometry_signed/geometry_margin motif descriptor. O/TP/OTHER
            # populations are produced later from the calibrated endpoint-core
            # sidecars only.
            hist_counts = np.zeros((len(sample_indices), len(depth_edges) - 1), dtype=np.int64)
            for j, index in enumerate(sample_indices):
                finite_depth = depth[index][np.isfinite(depth[index])]
                hist_counts[j], _ = np.histogram(finite_depth, bins=depth_edges)

            fp_table = pd.DataFrame(fp_rows)
            fp_summary = pd.DataFrame(fp_summary_rows)
            time_table = pd.DataFrame(time_rows)
            primary_table = pd.DataFrame(primary_carbon_rows)
            prefix = f"{surface}__{replicate}"
            fp_table.to_csv(output / f"{prefix}__first_passage_individual.csv.gz", index=False, compression="gzip")
            fp_summary.to_csv(output / f"{prefix}__first_passage_summary.csv", index=False)
            time_table.to_csv(output / f"{prefix}__penetration_time_series.csv.gz", index=False, compression="gzip")
            primary_table.to_csv(output / f"{prefix}__primary_transport_audit.csv.gz", index=False, compression="gzip")
            np.savez_compressed(
                output / f"{prefix}__depth_histogram.npz",
                sample_times=sample_times,
                depth_edges=depth_edges,
                counts=hist_counts,
            )

            def value_at_time(table: pd.DataFrame, threshold: float, field: str, target: float) -> float:
                g = table[np.isclose(table.threshold_layers, threshold)].sort_values("time_ps")
                if g.empty:
                    return float("nan")
                index = int(np.argmin(np.abs(g.time_ps.to_numpy(float) - target)))
                return float(g.iloc[index][field])

            primary_summary = fp_summary[np.isclose(fp_summary.threshold_layers, primary)].iloc[0]
            penetrated = primary_table[primary_table.first_passage_observed]
            return_fraction = float(penetrated.returned_after_first_passage.mean()) if len(penetrated) else np.nan
            reciprocating_fraction = float(penetrated.reciprocated_after_return.mean()) if len(penetrated) else np.nan
            summary = {
                "surface": surface,
                "replicate": replicate,
                "descriptor_file": str(descriptor),
                "n_frames": n_time,
                "n_carbons": n_carbon,
                "duration_ps": duration_ps,
                "median_frame_dt_ps": dt,
                "primary_threshold_layers": primary,
                "primary_rmst_ps": float(primary_summary.rmst_ps),
                "primary_median_first_passage_ps": float(primary_summary.median_first_passage_ps),
                "primary_censored_fraction": float(primary_summary.censored_fraction),
                "current_fraction_2ps": value_at_time(time_table, primary, "current_penetration_fraction", 2.0),
                "current_fraction_50ps": value_at_time(time_table, primary, "current_penetration_fraction", 50.0),
                "current_fraction_100ps": value_at_time(time_table, primary, "current_penetration_fraction", 100.0),
                "ever_fraction_2ps": value_at_time(time_table, primary, "ever_sustained_penetration_fraction", 2.0),
                "ever_fraction_50ps": value_at_time(time_table, primary, "ever_sustained_penetration_fraction", 50.0),
                "ever_fraction_100ps": value_at_time(time_table, primary, "ever_sustained_penetration_fraction", 100.0),
                "return_fraction_among_penetrated": return_fraction,
                "reciprocating_fraction_among_penetrated": reciprocating_fraction,
                "mean_final_depth_layers": float(np.nanmean(depth[-1])),
                "mean_maximum_depth_layers": float(np.nanmean(np.nanmax(depth, axis=0))),
                "time_interpretation": "biased_GS_NMD_protocol_time_not_experimental_real_time",
            }
            return {"ok": True, "surface": surface, "replicate": replicate, "summary": summary}
    except Exception as exc:
        return {
            "ok": False,
            "surface": task.get("surface"),
            "replicate": task.get("replicate"),
            "error": f"{type(exc).__name__}: {exc}",
            "traceback": traceback.format_exc(),
        }


def _aggregate_curve(table: pd.DataFrame, value_columns: list[str], group_columns: list[str]) -> pd.DataFrame:
    rows: list[dict] = []
    for key, group in table.groupby(group_columns, dropna=False, sort=True):
        if not isinstance(key, tuple):
            key = (key,)
        base = dict(zip(group_columns, key))
        for column in value_columns:
            mean, low, high = t_interval(group[column].to_numpy(float))
            rows.append(
                {
                    **base,
                    "metric": column,
                    "replicate_mean": mean,
                    "replicate_ci95_low": low,
                    "replicate_ci95_high": high,
                    "replicate_sd": float(np.nanstd(group[column].to_numpy(float), ddof=1)) if len(group) > 1 else 0.0,
                    "n_replicates": int(group.replicate.nunique()) if "replicate" in group else int(len(group)),
                }
            )
    return pd.DataFrame(rows)


def _aggregate_scalar(replicate_summary: pd.DataFrame, bootstrap_samples: int, bootstrap_seed: int) -> pd.DataFrame:
    metric_columns = [
        column
        for column in replicate_summary.columns
        if column not in {"surface", "replicate", "descriptor_file", "time_interpretation"}
        and pd.api.types.is_numeric_dtype(replicate_summary[column])
    ]
    rows: list[dict] = []
    for surface, group in replicate_summary.groupby("surface"):
        for metric in metric_columns:
            values = group[metric].to_numpy(float)
            finite = values[np.isfinite(values)]
            low, high = bootstrap_ci(finite, samples=bootstrap_samples, seed=bootstrap_seed)
            rows.append(
                {
                    "surface": surface,
                    "metric": metric,
                    "replicate_mean": float(np.mean(finite)) if len(finite) else np.nan,
                    "replicate_median": float(np.median(finite)) if len(finite) else np.nan,
                    "replicate_sd": float(np.std(finite, ddof=1)) if len(finite) > 1 else 0.0 if len(finite) == 1 else np.nan,
                    "bootstrap_ci95_low": low,
                    "bootstrap_ci95_high": high,
                    "n_replicates": int(len(finite)),
                }
            )
    return pd.DataFrame(rows)


def _pairwise_pvalue(pairwise: pd.DataFrame, metric: str, a: str, b: str) -> float:
    subset = pairwise[(pairwise.metric == metric) & (
        ((pairwise.surface_a == a) & (pairwise.surface_b == b))
        | ((pairwise.surface_a == b) & (pairwise.surface_b == a))
    )]
    return float(subset.holm_adjusted_p.iloc[0]) if len(subset) else float("nan")


def _assign_statistical_tiers(ranking: pd.DataFrame, pairwise: pd.DataFrame, metrics: list[str], alpha: float) -> pd.DataFrame:
    ranking = ranking.copy().reset_index(drop=True)
    remaining = list(ranking.surface.astype(str))
    tier_map: dict[str, str] = {}
    tier_number = 0
    while remaining:
        leader = remaining[0]
        members = [leader]
        for candidate in remaining[1:]:
            pvalues = [_pairwise_pvalue(pairwise, metric, leader, candidate) for metric in metrics]
            if all((not np.isfinite(value)) or value >= alpha for value in pvalues):
                members.append(candidate)
        label = chr(ord("A") + tier_number) if tier_number < 26 else f"T{tier_number + 1}"
        for member in members:
            tier_map[member] = label
        remaining = [surface for surface in remaining if surface not in members]
        tier_number += 1
    ranking["statistical_tier"] = ranking.surface.map(tier_map)
    ranking["descriptive_rank"] = np.arange(1, len(ranking) + 1)
    ranking["ranking_interpretation"] = "tiers indicate no Holm-adjusted difference from the tier leader across all configured primary metrics; non-significance is not proof of equivalence"
    return ranking


def _ranking_statement(ranking: pd.DataFrame) -> str:
    pieces = []
    for _, group in ranking.groupby("statistical_tier", sort=False):
        ordered = [str(value).replace("Fe", "Fe(") + ")" if str(value).startswith("Fe") else str(value) for value in group.surface]
        # Repair labels such as Fe(111) from Fe111.
        ordered = [f"Fe({value[2:]})" if value.startswith("Fe") and "(" not in value else value for value in group.surface.astype(str)]
        pieces.append(" ≈ ".join(ordered))
    return " > ".join(pieces)


def run_kinetics(
    descriptor_dir: Path,
    output_root: Path,
    config: dict,
    workers: int = 30,
) -> dict[str, Any]:
    output_root = Path(output_root)
    replicate_dir = output_root / "replicates"
    replicate_dir.mkdir(parents=True, exist_ok=True)
    tasks = [
        {
            "descriptor": str(Path(descriptor_dir) / f"{surface}__{replicate}.h5"),
            "output": str(replicate_dir),
            "surface": surface,
            "replicate": replicate,
            "config": config,
        }
        for surface, replicate in CASES
    ]
    results: list[dict] = []
    worker_count = min(max(1, int(workers)), len(tasks))
    if worker_count == 1:
        for task in tasks:
            results.append(_worker(task))
    else:
        with cf.ProcessPoolExecutor(max_workers=worker_count) as pool:
            future_map = {pool.submit(_worker, task): task for task in tasks}
            for future in cf.as_completed(future_map):
                results.append(future.result())
    errors = [result for result in results if not result.get("ok")]
    if errors:
        (output_root / "KINETICS_ERRORS.json").write_text(json.dumps(errors, indent=2), encoding="utf-8")
        raise RuntimeError(f"Kinetics failed for {len(errors)} cases; see KINETICS_ERRORS.json")

    replicate_summary = pd.DataFrame([result["summary"] for result in results]).sort_values(["surface", "replicate"])
    replicate_summary.to_csv(output_root / "kinetics_summary_by_replicate.csv", index=False)

    time_tables = [pd.read_csv(path, low_memory=False) for path in sorted(replicate_dir.glob("*__penetration_time_series.csv.gz"))]
    time_series = pd.concat(time_tables, ignore_index=True)
    time_series.to_csv(output_root / "penetration_time_series_by_replicate.csv.gz", index=False, compression="gzip")
    curve = _aggregate_curve(
        time_series,
        ["current_penetration_fraction", "ever_sustained_penetration_fraction", "km_survival", "km_cumulative_incidence"],
        ["surface", "time_ps", "threshold_layers"],
    )
    curve.to_csv(output_root / "penetration_time_series_by_surface.csv", index=False)

    # Motif populations are intentionally absent from the kinetics stage.
    # They are generated by the endpoint-population stage after Q4/topology
    # calibration and stable endpoint construction.

    fp_summary_tables = [pd.read_csv(path, low_memory=False) for path in sorted(replicate_dir.glob("*__first_passage_summary.csv"))]
    fp_summary = pd.concat(fp_summary_tables, ignore_index=True).sort_values(["surface", "replicate", "threshold_layers"])
    fp_summary.to_csv(output_root / "first_passage_summary_by_replicate.csv", index=False)
    fp_surface = _aggregate_curve(
        fp_summary,
        ["censored_fraction", "rmst_ps", "median_first_passage_ps"],
        ["surface", "threshold_layers"],
    )
    fp_surface.to_csv(output_root / "first_passage_summary_by_surface.csv", index=False)

    scalar_surface = _aggregate_scalar(
        replicate_summary,
        bootstrap_samples=int(config["statistics"]["bootstrap_samples"]),
        bootstrap_seed=int(config["statistics"]["bootstrap_seed"]),
    )
    scalar_surface.to_csv(output_root / "kinetics_summary_by_surface.csv", index=False)

    primary = float(config["kinetics"]["primary_threshold_layers"])
    primary_fp = fp_summary[np.isclose(fp_summary.threshold_layers, primary)].copy()
    pairwise_source = replicate_summary.copy()
    pairwise = surface_pairwise_tests(
        pairwise_source,
        ["primary_rmst_ps", "ever_fraction_100ps", "current_fraction_100ps"],
    )
    pairwise.to_csv(output_root / "pairwise_facet_tests.csv", index=False)

    ranking = replicate_summary.groupby("surface", as_index=False).agg(
        primary_rmst_ps=("primary_rmst_ps", "mean"),
        ever_fraction_100ps=("ever_fraction_100ps", "mean"),
        current_fraction_100ps=("current_fraction_100ps", "mean"),
        mean_maximum_depth_layers=("mean_maximum_depth_layers", "mean"),
    )
    ranking["rank_by_lower_rmst"] = ranking.primary_rmst_ps.rank(method="min", ascending=True).astype(int)
    ranking["rank_by_higher_ever_fraction_100ps"] = ranking.ever_fraction_100ps.rank(method="min", ascending=False).astype(int)
    ranking["rank_by_higher_current_fraction_100ps"] = ranking.current_fraction_100ps.rank(method="min", ascending=False).astype(int)
    ranking["composite_rank_sum"] = (
        ranking.rank_by_lower_rmst
        + ranking.rank_by_higher_ever_fraction_100ps
        + ranking.rank_by_higher_current_fraction_100ps
    )
    ranking = ranking.sort_values(["composite_rank_sum", "primary_rmst_ps", "surface"]).reset_index(drop=True)
    ranking = _assign_statistical_tiers(
        ranking,
        pairwise,
        list(config["statistics"].get("ranking_metrics", ["primary_rmst_ps", "ever_fraction_100ps", "current_fraction_100ps"])),
        float(config["statistics"].get("ranking_alpha", 0.05)),
    )
    ranking["ranking_statement"] = _ranking_statement(ranking)
    ranking.to_csv(output_root / "facet_kinetic_ranking.csv", index=False)

    threshold_rows = []
    for threshold, group in fp_surface[fp_surface.metric == "rmst_ps"].groupby("threshold_layers"):
        ordered = group.sort_values(["replicate_mean", "surface"]).reset_index(drop=True)
        for rank, (_, row) in enumerate(ordered.iterrows(), 1):
            threshold_rows.append({
                "threshold_layers": float(threshold),
                "surface": row.surface,
                "mean_rmst_ps": float(row.replicate_mean),
                "ci95_low": float(row.replicate_ci95_low),
                "ci95_high": float(row.replicate_ci95_high),
                "descriptive_rank": rank,
                "interpretation": "threshold-specific descriptive order; use pairwise tests before asserting differences",
            })
    pd.DataFrame(threshold_rows).to_csv(output_root / "threshold_dependent_ranking.csv", index=False)

    # Aggregate depth histograms by surface.
    heatmap_rows: list[dict] = []
    for surface in SURFACES:
        files = sorted(replicate_dir.glob(f"{surface}__rep*__depth_histogram.npz"))
        aggregate = None
        sample_times = None
        edges = None
        for path in files:
            payload = np.load(path)
            counts = np.asarray(payload["counts"], dtype=np.int64)
            if aggregate is None:
                aggregate = counts.copy()
                sample_times = np.asarray(payload["sample_times"], float)
                edges = np.asarray(payload["depth_edges"], float)
            else:
                if counts.shape != aggregate.shape:
                    raise ValueError(f"depth histogram shape mismatch: {path}")
                aggregate += counts
        if aggregate is None or sample_times is None or edges is None:
            continue
        centers = 0.5 * (edges[:-1] + edges[1:])
        row_sum = aggregate.sum(axis=1, keepdims=True)
        probability = np.divide(aggregate, row_sum, out=np.zeros_like(aggregate, dtype=float), where=row_sum > 0)
        for i, time in enumerate(sample_times):
            for j, center in enumerate(centers):
                heatmap_rows.append(
                    {
                        "surface": surface,
                        "time_ps": float(time),
                        "depth_bin_center_layers": float(center),
                        "count": int(aggregate[i, j]),
                        "probability": float(probability[i, j]),
                    }
                )
    heatmap = pd.DataFrame(heatmap_rows)
    heatmap.to_csv(output_root / "depth_time_histogram_by_surface.csv.gz", index=False, compression="gzip")

    # Consolidated primary carbon audit, useful for return/reciprocation statistics.
    primary_tables = [pd.read_csv(path, low_memory=False) for path in sorted(replicate_dir.glob("*__primary_transport_audit.csv.gz"))]
    primary_audit = pd.concat(primary_tables, ignore_index=True)
    primary_audit.to_csv(output_root / "primary_transport_audit_all_carbons.csv.gz", index=False, compression="gzip")

    return {
        "successful_cases": len(results),
        "replicate_summary": str(output_root / "kinetics_summary_by_replicate.csv"),
        "surface_summary": str(output_root / "kinetics_summary_by_surface.csv"),
        "primary_threshold_layers": primary,
        "ranking": ranking.to_dict(orient="records"),
    }
