from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from .pbc import align_to_reference_images, minimum_image

@dataclass
class AffineFit:
    linear: np.ndarray
    translation: np.ndarray
    rms_A: float
    max_residual_A: float
    condition_number: float
    rotation: np.ndarray
    strain: np.ndarray
    ok: bool
    reason: str
    model: str = 'full_3d'


def _z_layer_groups(points: np.ndarray, tolerance_A: float) -> list[np.ndarray]:
    """Return deterministic Fe-layer groups from a reference slab geometry."""
    z = np.asarray(points, float)[:, 2]
    order = np.argsort(z, kind='stable')
    if not len(order):
        return []
    cuts = np.flatnonzero(np.diff(z[order]) > float(tolerance_A)) + 1
    return [group for group in np.split(order, cuts) if len(group)]


def _spatially_diverse_ids(points: np.ndarray, ids: np.ndarray, count: int) -> np.ndarray:
    """Deterministic farthest-point sampling within one Fe layer."""
    ids = np.asarray(ids, dtype=int)
    if count >= len(ids):
        return ids.copy()
    xyz = np.asarray(points, float)[ids]
    chosen: list[int] = []
    # Start at a boundary rather than at a potentially dense central region.
    first = int(np.argmax(np.sum((xyz - xyz.mean(axis=0)) ** 2, axis=1)))
    chosen.append(first)
    nearest2 = np.sum((xyz - xyz[first]) ** 2, axis=1)
    nearest2[first] = -1.0
    while len(chosen) < count:
        nxt = int(np.argmax(nearest2))
        if nearest2[nxt] < 0:
            break
        chosen.append(nxt)
        nearest2 = np.minimum(nearest2, np.sum((xyz - xyz[nxt]) ** 2, axis=1))
        nearest2[chosen] = -1.0
    return ids[np.asarray(chosen, dtype=int)]


def select_global_anchor_ids(reference_fe: np.ndarray, max_count: int = 256,
                             layer_tolerance_A: float = 0.75) -> np.ndarray:
    """Choose Fe-ID anchors across *all* slab layers and lateral positions.

    Atom records in some trajectories are ordered layer-by-layer.  Selecting every
    nth record can then select only one plane, which makes a 3-D affine fit
    mathematically singular even for an otherwise valid slab.  This selector is
    based solely on immutable frame-0 Fe global IDs and is therefore independent
    of carbon coordination, site labels, and any Fe--C cutoff.
    """
    ref = np.asarray(reference_fe, float)
    if ref.ndim != 2 or ref.shape[1] != 3:
        raise ValueError('reference_fe must be an (N,3) array')
    target = min(max(1, int(max_count)), len(ref))
    if target == len(ref):
        return np.arange(len(ref), dtype=int)
    groups = _z_layer_groups(ref, layer_tolerance_A)
    if not groups:
        return np.empty(0, dtype=int)
    sizes = np.asarray([len(group) for group in groups], dtype=int)
    # Every physical Fe layer is represented before additional anchors are added.
    quota = np.minimum(sizes, 1)
    if int(quota.sum()) > target:
        # This unusual case is still deterministic and samples layers through z.
        keep = np.linspace(0, len(groups) - 1, target, dtype=int)
        quota[:] = 0
        quota[np.unique(keep)] = 1
    ideal = target * sizes / float(sizes.sum())
    while int(quota.sum()) < target:
        room = quota < sizes
        if not np.any(room):
            break
        score = ideal - quota
        score[~room] = -np.inf
        quota[int(np.argmax(score))] += 1
    selected = [_spatially_diverse_ids(ref, group, int(count))
                for group, count in zip(groups, quota) if count]
    return np.concatenate(selected).astype(int, copy=False)


def polar_decomposition(linear: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    u, s, vt = np.linalg.svd(np.asarray(linear, float))
    r = u @ vt
    if np.linalg.det(r) < 0:
        u[:, -1] *= -1
        s[-1] *= -1
        r = u @ vt
    stretch = vt.T @ np.diag(s) @ vt
    return r, stretch - np.eye(3)


def fit_affine(reference: np.ndarray, current: np.ndarray, ridge: float = 1e-8,
               max_condition: float = 1e8, residual_limit_A: float = 0.35) -> AffineFit:
    ref = np.asarray(reference, float)
    cur = np.asarray(current, float)
    if ref.shape != cur.shape or ref.ndim != 2 or ref.shape[1] != 3:
        raise ValueError('reference/current must be matching (N,3) arrays')
    if len(ref) < 4:
        return AffineFit(np.eye(3), np.zeros(3), np.inf, np.inf, np.inf,
                         np.eye(3), np.zeros((3,3)), False, 'insufficient_anchors')
    x0 = ref.mean(axis=0); y0 = cur.mean(axis=0)
    x = ref - x0; y = cur - y0
    singular = np.linalg.svd(x, compute_uv=False)
    scale = float(singular[0]) if len(singular) else 0.0
    numerical_rank = int(np.count_nonzero(singular > max(1e-7, scale * 1e-7)))
    if numerical_rank >= 3:
        xtx = x.T @ x + ridge * np.eye(3)
        cond = float(np.linalg.cond(xtx))
        linear = np.linalg.solve(xtx, x.T @ y)
        translation = y0 - x0 @ linear
        model = 'full_3d'
    else:
        # A genuine monolayer cannot identify an arbitrary 3-D affine tensor.
        # Fit its lateral affine deformation and rigid normal translation instead.
        x2 = x[:, :2]; y2 = y[:, :2]
        rank2 = int(np.linalg.matrix_rank(x2, tol=max(1e-7, float(np.linalg.norm(x2)) * 1e-7)))
        if rank2 < 2:
            return AffineFit(np.eye(3), np.zeros(3), np.inf, np.inf, np.inf,
                             np.eye(3), np.zeros((3, 3)), False,
                             'insufficient_lateral_anchor_geometry', 'slab_lateral_2d')
        xtx2 = x2.T @ x2 + ridge * np.eye(2)
        cond = float(np.linalg.cond(xtx2))
        linear = np.eye(3)
        linear[:2, :2] = np.linalg.solve(xtx2, x2.T @ y2)
        translation = np.zeros(3)
        translation[:2] = y0[:2] - x0[:2] @ linear[:2, :2]
        translation[2] = y0[2] - x0[2]
        model = 'slab_lateral_2d'
    pred = ref @ linear + translation
    residual = np.linalg.norm(pred - cur, axis=1)
    rms = float(np.sqrt(np.mean(residual**2)))
    mx = float(np.max(residual))
    rotation, strain = polar_decomposition(linear)
    ok = bool(np.isfinite(rms) and cond <= max_condition and rms <= residual_limit_A)
    reason = 'ok' if ok else ('ill_conditioned' if cond > max_condition else 'high_residual')
    return AffineFit(linear, translation, rms, mx, cond, rotation, strain, ok, reason, model)


def robust_affine(reference: np.ndarray, current: np.ndarray, min_anchors: int = 6,
                  trim_quantile: float = 0.80, residual_floor_A: float = 0.18,
                  residual_limit_A: float = 0.35) -> tuple[AffineFit, np.ndarray]:
    ref = np.asarray(reference, float); cur = np.asarray(current, float)
    keep = np.arange(len(ref))
    fit = fit_affine(ref, cur, residual_limit_A=residual_limit_A)
    for _ in range(4):
        if len(keep) < min_anchors:
            break
        fit = fit_affine(ref[keep], cur[keep], residual_limit_A=residual_limit_A)
        pred = ref[keep] @ fit.linear + fit.translation
        residual = np.linalg.norm(pred - cur[keep], axis=1)
        cutoff = max(residual_floor_A, float(np.quantile(residual, trim_quantile)))
        new_keep = keep[residual <= cutoff + 1e-12]
        if len(new_keep) < min_anchors or len(new_keep) == len(keep):
            break
        keep = new_keep
    if len(keep) < min_anchors:
        fit = AffineFit(fit.linear, fit.translation, fit.rms_A, fit.max_residual_A,
                        fit.condition_number, fit.rotation, fit.strain, False,
                        'insufficient_inliers', fit.model)
    return fit, keep


def map_frame_to_reference(reference_fe: np.ndarray, current_fe_raw: np.ndarray,
                           carbon_unwrapped: np.ndarray, neighbor_fe_local_ids: np.ndarray,
                           cell: np.ndarray, pbc=(True,True,False),
                           global_anchor_ids: np.ndarray | None = None,
                           residual_limit_A: float = 0.35) -> tuple[np.ndarray, np.ndarray, AffineFit]:
    """Map all carbon coordinates into a common reference lattice frame.

    One frame-global affine fit captures translation/rotation/strain. A per-carbon
    median residual of tracked neighboring Fe atoms adds a local translation correction.
    """
    n_fe = len(reference_fe)
    if global_anchor_ids is None:
        global_anchor_ids = select_global_anchor_ids(reference_fe, 256)
    predicted_seed = reference_fe[global_anchor_ids]
    current_img = align_to_reference_images(current_fe_raw[global_anchor_ids], predicted_seed, cell, pbc)
    fit = fit_affine(predicted_seed, current_img, residual_limit_A=residual_limit_A)
    pred_all = reference_fe @ fit.linear + fit.translation
    obs_all = align_to_reference_images(current_fe_raw, pred_all, cell, pbc)
    residual_all = obs_all - pred_all
    ids = np.asarray(neighbor_fe_local_ids, dtype=int)
    valid = ids >= 0
    safe = np.where(valid, ids, 0)
    local_res = residual_all[safe]
    local_res[~valid] = np.nan
    local_shift = np.nanmedian(local_res, axis=1)
    local_shift = np.where(np.isfinite(local_shift), local_shift, 0.0)
    local_rms = np.sqrt(np.nanmean(np.sum((local_res - local_shift[:,None,:])**2, axis=2), axis=1))
    inv = np.linalg.inv(fit.linear)
    mapped = (np.asarray(carbon_unwrapped, float) - fit.translation - local_shift) @ inv
    return mapped, local_rms, fit


def refine_local_event(reference_fe: np.ndarray, source_fe_raw: np.ndarray, destination_fe_raw: np.ndarray,
                       anchor_ids: np.ndarray, cell: np.ndarray, pbc=(True,True,False),
                       min_anchors: int = 6, residual_limit_A: float = 0.35) -> tuple[AffineFit, np.ndarray]:
    ids = np.unique(np.asarray(anchor_ids, int))
    ids = ids[(ids >= 0) & (ids < len(reference_fe))]
    if len(ids) < min_anchors:
        return robust_affine(np.empty((0,3)), np.empty((0,3)), min_anchors=min_anchors)
    src = source_fe_raw[ids]
    dst = align_to_reference_images(destination_fe_raw[ids], src, cell, pbc)
    return robust_affine(src, dst, min_anchors=min_anchors, residual_limit_A=residual_limit_A)
