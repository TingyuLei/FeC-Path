from __future__ import annotations

import itertools
import math
from pathlib import Path
from typing import Iterable

import numpy as np

from ..raw.xyz import iter_xyz

SUBSETS_7_CHOOSE_6 = np.asarray(
    [[index for index in range(7) if index != omitted] for omitted in range(7)],
    dtype=np.int8,
)

MOTIF_TP = np.int8(-1)
MOTIF_INTERMEDIATE = np.int8(0)
MOTIF_O = np.int8(1)

CN_UNRESOLVED = np.int8(0)
CN5 = np.int8(5)
CN6 = np.int8(6)
CN7 = np.int8(7)


def minimum_image(vectors: np.ndarray, cell: np.ndarray, pbc: tuple[bool, bool, bool]) -> np.ndarray:
    values = np.asarray(vectors, dtype=np.float64)
    matrix = np.asarray(cell, dtype=np.float64)
    fractional = values @ np.linalg.inv(matrix)
    for axis, periodic in enumerate(pbc):
        if periodic:
            fractional[..., axis] -= np.rint(fractional[..., axis])
    return fractional @ matrix


def q4_from_vectors(vectors: np.ndarray) -> np.ndarray:
    """Vectorized Steinhardt Q4 using the addition theorem.

    Input shape is (..., N, 3), normally N=6. The implementation is
    mathematically equivalent to the spherical-harmonic definition but avoids
    repeated special-function calls.
    """
    values = np.asarray(vectors, dtype=np.float64)
    norms = np.linalg.norm(values, axis=-1)
    valid = np.all(np.isfinite(norms) & (norms > 1e-12), axis=-1)
    unit = values / np.maximum(norms[..., None], 1e-12)
    cosine = np.einsum('...ik,...jk->...ij', unit, unit, optimize=True)
    cosine = np.clip(cosine, -1.0, 1.0)
    p4 = (35.0 * cosine**4 - 30.0 * cosine**2 + 3.0) / 8.0
    count = values.shape[-2]
    result = np.sqrt(np.maximum(np.sum(p4, axis=(-2, -1)) / float(count * count), 0.0))
    return np.where(valid, result, np.nan)


def rank_gap_state(
    distances: np.ndarray,
    dominance_threshold: float = 0.01,
    absolute_gap_threshold: float = 0.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return candidate shell CN, dominance, and the three logarithmic gaps.

    This is a *geometric shell candidate*, not a dynamic mechanism label.
    Dynamic CN5/CN6/CN7 requires Fe-identity chronology and residence.
    """
    d = np.asarray(distances, dtype=np.float64)
    if d.shape[-1] < 8:
        raise ValueError('At least eight ranked Fe distances are required')
    pairs = np.stack(
        [
            np.log(np.maximum(d[..., 5], 1e-12) / np.maximum(d[..., 4], 1e-12)),
            np.log(np.maximum(d[..., 6], 1e-12) / np.maximum(d[..., 5], 1e-12)),
            np.log(np.maximum(d[..., 7], 1e-12) / np.maximum(d[..., 6], 1e-12)),
        ],
        axis=-1,
    )
    order = np.argsort(pairs, axis=-1)
    winner = order[..., -1]
    largest = np.take_along_axis(pairs, winner[..., None], axis=-1)[..., 0]
    second = np.take_along_axis(pairs, order[..., -2, None], axis=-1)[..., 0]
    dominance = largest - second
    finite = np.all(np.isfinite(pairs), axis=-1)
    resolved = finite & (dominance >= dominance_threshold - 1e-12) & (largest >= absolute_gap_threshold - 1e-12)
    mapping = np.asarray([5, 6, 7], dtype=np.int8)
    state = np.where(resolved, mapping[winner], CN_UNRESOLVED).astype(np.int8)
    return state, dominance.astype(np.float32), pairs.astype(np.float32)


def motif_from_q4(q4: np.ndarray, tp_max: float, o_min: float) -> np.ndarray:
    values = np.asarray(q4, dtype=np.float64)
    result = np.full(values.shape, MOTIF_INTERMEDIATE, dtype=np.int8)
    result[np.isfinite(values) & (values <= tp_max + 1e-12)] = MOTIF_TP
    result[np.isfinite(values) & (values >= o_min - 1e-12)] = MOTIF_O
    return result


def select_six_core(
    first_seven_vectors: np.ndarray,
    shell_state: np.ndarray,
    o_reference_q4: float,
    tp_reference_q4: float,
    o_scale: float = 0.12,
    tp_scale: float = 0.12,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Select the six-Fe core and return Q4, omitted rank, nearest-six Q4.

    For CN6 candidates the nearest six are retained. For CN7 candidates all
    seven six-member subsets are examined and the subset nearest either the O
    or TP endpoint reference is selected. CN5/unresolved frames retain the
    nearest-six diagnostic Q4 but are not endpoint-eligible by themselves.
    """
    vectors = np.asarray(first_seven_vectors, dtype=np.float64)
    states = np.asarray(shell_state, dtype=np.int8)
    if vectors.shape[-2:] != (7, 3):
        raise ValueError(f'Expected (...,7,3), received {vectors.shape}')
    nearest = q4_from_vectors(vectors[..., :6, :])
    flat = vectors.reshape((-1, 7, 3))
    subsets = flat[:, SUBSETS_7_CHOOSE_6, :]
    q4_all = q4_from_vectors(subsets).reshape(vectors.shape[:-2] + (7,))
    o_distance = np.abs(q4_all - float(o_reference_q4)) / max(float(o_scale), 1e-12)
    tp_distance = np.abs(q4_all - float(tp_reference_q4)) / max(float(tp_scale), 1e-12)
    score = np.minimum(o_distance, tp_distance)
    omitted = np.argmin(score, axis=-1).astype(np.uint8)
    selected = np.take_along_axis(q4_all, omitted[..., None], axis=-1)[..., 0]
    use_subset = states == CN7
    q4_core = np.where(use_subset, selected, nearest)
    omitted = np.where(use_subset, omitted, np.uint8(6)).astype(np.uint8)
    return q4_core.astype(np.float32), omitted, nearest.astype(np.float32)


def endpoint_reference_q4(path: Path, endpoint_indices: Iterable[int]) -> list[float]:
    requested = set(int(value) for value in endpoint_indices)
    values: list[float] = []
    for frame in iter_xyz(Path(path)):
        if frame.index not in requested:
            continue
        if frame.lattice is None:
            raise ValueError(f'Missing lattice in {path}, frame {frame.index}')
        carbon = frame.positions[frame.symbols == 'C']
        iron = frame.positions[frame.symbols == 'Fe']
        if len(carbon) != 1 or len(iron) < 8:
            raise ValueError(f'Reference {path} requires one C and at least eight Fe')
        vectors = minimum_image(iron - carbon[0], frame.lattice, frame.pbc)
        order = np.argsort(np.linalg.norm(vectors, axis=1))
        values.append(float(q4_from_vectors(vectors[order[:6]][None, ...])[0]))
    if len(values) != len(requested):
        raise ValueError(f'Not all endpoint frames were found in {path}')
    return values


def core_ids_from_ranked(ranked_ids: np.ndarray, shell_state: int, omitted_rank: int) -> tuple[int, ...]:
    """Return the selected six-Fe core.

    For a CN7 shell candidate, ``omitted_rank`` identifies the cap excluded from
    the first seven neighbours. For CN6 and all other states, the nearest six
    are retained. This keeps endpoint-core identity separate from cap proximity.
    """
    ids = [int(value) for value in np.asarray(ranked_ids).tolist()]
    if int(shell_state) == 7 and 0 <= int(omitted_rank) < 7:
        core = [value for rank, value in enumerate(ids[:7]) if rank != int(omitted_rank)]
        return tuple(sorted(core[:6]))
    return tuple(sorted(ids[:6]))


def active_shell_ids(ranked_ids: np.ndarray, shell_state: int, omitted_rank: int) -> tuple[int, ...]:
    ids = [int(value) for value in np.asarray(ranked_ids).tolist()]
    if shell_state == 5:
        return tuple(sorted(ids[:5]))
    if shell_state == 6:
        return tuple(sorted(ids[:6]))
    if shell_state == 7:
        return tuple(sorted(ids[:7]))
    return tuple()
