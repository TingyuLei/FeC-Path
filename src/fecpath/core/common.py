from __future__ import annotations

import hashlib
import itertools
import json
import math
import os
import re
import shutil
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np
import pandas as pd

SURFACES = ("Fe100", "Fe110", "Fe111", "Fe211", "Fe310")
REPLICATES = tuple(f"rep{i:02d}" for i in range(1, 7))
CASES = tuple((s, r) for s in SURFACES for r in REPLICATES)
SURFACE_LABELS = {
    "Fe100": "Fe(100)",
    "Fe110": "Fe(110)",
    "Fe111": "Fe(111)",
    "Fe211": "Fe(211)",
    "Fe310": "Fe(310)",
}


def parse_bool(values: pd.Series | Iterable) -> pd.Series:
    series = values if isinstance(values, pd.Series) else pd.Series(values)
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False).astype(bool)
    if pd.api.types.is_numeric_dtype(series):
        return series.fillna(0).astype(float).ne(0)
    return series.fillna("").astype(str).str.strip().str.lower().isin(
        {"1", "true", "t", "yes", "y", "pass", "passed"}
    )


def safe_read_csv(path: Path, **kwargs) -> pd.DataFrame:
    if not Path(path).is_file() or Path(path).stat().st_size == 0:
        return pd.DataFrame()
    try:
        return pd.read_csv(path, low_memory=False, **kwargs)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def read_json(path: Path, default=None):
    if not Path(path).is_file():
        return default
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write_json(path: Path, payload) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False, sort_keys=True), encoding="utf-8")


def sha256_file(path: Path, chunk: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        while True:
            block = handle.read(chunk)
            if not block:
                break
            digest.update(block)
    return digest.hexdigest()


def bootstrap_ci(values: Sequence[float], samples: int = 5000, seed: int = 20260731) -> tuple[float, float]:
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return float("nan"), float("nan")
    if len(x) == 1:
        return float(x[0]), float(x[0])
    rng = np.random.default_rng(seed)
    indices = rng.integers(0, len(x), size=(int(samples), len(x)))
    means = x[indices].mean(axis=1)
    return float(np.quantile(means, 0.025)), float(np.quantile(means, 0.975))


def t_interval(values: Sequence[float], confidence: float = 0.95) -> tuple[float, float, float]:
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return float("nan"), float("nan"), float("nan")
    mean = float(np.mean(x))
    if len(x) == 1:
        return mean, mean, mean
    try:
        from scipy.stats import t as student_t

        critical = float(student_t.ppf(0.5 + confidence / 2.0, len(x) - 1))
    except Exception:
        critical = 1.96
    sem = float(np.std(x, ddof=1) / math.sqrt(len(x)))
    return mean, mean - critical * sem, mean + critical * sem


def hedges_g(a: Sequence[float], b: Sequence[float]) -> float:
    x = np.asarray(a, float)
    y = np.asarray(b, float)
    x = x[np.isfinite(x)]
    y = y[np.isfinite(y)]
    if len(x) < 2 or len(y) < 2:
        return float("nan")
    pooled_var = ((len(x) - 1) * np.var(x, ddof=1) + (len(y) - 1) * np.var(y, ddof=1)) / (len(x) + len(y) - 2)
    if pooled_var <= 0:
        return 0.0
    d = (np.mean(x) - np.mean(y)) / math.sqrt(pooled_var)
    correction = 1.0 - 3.0 / max(4.0 * (len(x) + len(y)) - 9.0, 1.0)
    return float(d * correction)


def exact_permutation_pvalue(a: Sequence[float], b: Sequence[float]) -> float:
    x = np.asarray(a, float)
    y = np.asarray(b, float)
    x = x[np.isfinite(x)]
    y = y[np.isfinite(y)]
    if len(x) == 0 or len(y) == 0:
        return float("nan")
    pooled = np.concatenate([x, y])
    n_a = len(x)
    observed = abs(float(np.mean(x) - np.mean(y)))
    total = 0
    extreme = 0
    all_indices = range(len(pooled))
    for selected in itertools.combinations(all_indices, n_a):
        mask = np.zeros(len(pooled), dtype=bool)
        mask[list(selected)] = True
        difference = abs(float(np.mean(pooled[mask]) - np.mean(pooled[~mask])))
        total += 1
        if difference + 1e-15 >= observed:
            extreme += 1
    return float(extreme / total) if total else float("nan")


def holm_adjust(pvalues: Sequence[float]) -> np.ndarray:
    p = np.asarray(pvalues, float)
    out = np.full(p.shape, np.nan)
    valid = np.flatnonzero(np.isfinite(p))
    if not len(valid):
        return out
    order = valid[np.argsort(p[valid])]
    running = 0.0
    m = len(order)
    for rank, index in enumerate(order):
        adjusted = min(1.0, (m - rank) * p[index])
        running = max(running, adjusted)
        out[index] = running
    return out


def surface_pairwise_tests(
    replicate_table: pd.DataFrame,
    metric_columns: Sequence[str],
) -> pd.DataFrame:
    rows: list[dict] = []
    for metric in metric_columns:
        for surface_a, surface_b in itertools.combinations(SURFACES, 2):
            a = replicate_table.loc[replicate_table.surface == surface_a, metric].to_numpy(float)
            b = replicate_table.loc[replicate_table.surface == surface_b, metric].to_numpy(float)
            rows.append(
                {
                    "metric": metric,
                    "surface_a": surface_a,
                    "surface_b": surface_b,
                    "mean_a": float(np.nanmean(a)),
                    "mean_b": float(np.nanmean(b)),
                    "mean_difference_a_minus_b": float(np.nanmean(a) - np.nanmean(b)),
                    "hedges_g": hedges_g(a, b),
                    "exact_permutation_p": exact_permutation_pvalue(a, b),
                }
            )
    table = pd.DataFrame(rows)
    if len(table):
        table["holm_adjusted_p"] = np.nan
        for metric, indices in table.groupby("metric").groups.items():
            table.loc[list(indices), "holm_adjusted_p"] = holm_adjust(table.loc[list(indices), "exact_permutation_p"])
    return table


def copy_if_small(src: Path, dst_dir: Path, max_bytes: int = 50 * 1024 * 1024) -> tuple[bool, str]:
    src = Path(src)
    if not src.is_file():
        return False, "missing"
    if src.stat().st_size > max_bytes:
        return False, "too_large"
    dst_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst_dir / src.name)
    return True, "copied"


def sanitize_filename(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value)).strip("_")
