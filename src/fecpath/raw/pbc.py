from __future__ import annotations
import numpy as np


def _as_cells(cells: np.ndarray, n_frames: int) -> np.ndarray:
    arr = np.asarray(cells, dtype=float)
    if arr.shape == (3, 3):
        arr = np.broadcast_to(arr, (n_frames, 3, 3)).copy()
    if arr.shape != (n_frames, 3, 3):
        raise ValueError(f"cells must be (3,3) or (T,3,3), got {arr.shape}")
    if np.any(~np.isfinite(arr)) or np.any(np.abs(np.linalg.det(arr)) < 1e-10):
        raise ValueError("cells contain non-finite or singular matrices")
    return arr


def minimum_image(vectors: np.ndarray, cell: np.ndarray, pbc=(True, True, False)) -> np.ndarray:
    """Apply a single, shared minimum-image implementation to arbitrary vectors."""
    vec = np.asarray(vectors, dtype=float)
    c = np.asarray(cell, dtype=float)
    frac = vec @ np.linalg.inv(c)
    for axis, periodic in enumerate(pbc):
        if periodic:
            frac[..., axis] -= np.rint(frac[..., axis])
    return frac @ c


def align_to_reference_images(current: np.ndarray, predicted: np.ndarray, cell: np.ndarray,
                              pbc=(True, True, False)) -> np.ndarray:
    """Return periodic images of current positions nearest predicted positions."""
    return np.asarray(predicted, float) + minimum_image(np.asarray(current, float) - predicted, cell, pbc)


def unwrap_cartesian(positions: np.ndarray, cells: np.ndarray,
                     pbc=(True, True, False)) -> np.ndarray:
    """Incremental Cartesian unwrap supporting a time-dependent triclinic cell.

    Each increment is minimum-imaged with the destination-frame cell, then accumulated.
    This avoids mixing wrapped Cartesian positions with uncorrected displacements.
    """
    pos = np.asarray(positions, dtype=float)
    if pos.ndim < 2 or pos.shape[-1] != 3:
        raise ValueError("positions must have shape (T,...,3)")
    t = pos.shape[0]
    cs = _as_cells(cells, t)
    out = np.empty_like(pos, dtype=float)
    out[0] = pos[0]
    for i in range(1, t):
        delta = minimum_image(pos[i] - pos[i - 1], cs[i], pbc)
        out[i] = out[i - 1] + delta
    return out


def displacement(a: np.ndarray, b: np.ndarray, cell: np.ndarray | None = None,
                 pbc=(True, True, False), already_unwrapped: bool = False) -> np.ndarray:
    delta = np.asarray(b, float) - np.asarray(a, float)
    if already_unwrapped:
        return delta
    if cell is None:
        raise ValueError("cell is required when already_unwrapped=False")
    return minimum_image(delta, cell, pbc)
