"""Composite O/TP motif descriptors shared by production and path regressions.

The descriptor deliberately answers only a local-shape question.  It does not
define a migration event or a coordination mechanism.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

try:
    from scipy.special import sph_harm_y as _sph_harm_y
    _NEW_SPH_API = True
except ImportError:  # scipy < 1.15
    from scipy.special import sph_harm as _sph_harm
    _NEW_SPH_API = False

from .xyz import XYZFrame, iter_xyz
from .pbc import minimum_image


@dataclass(frozen=True)
class GeometryPrototype:
    name: str
    q4: float
    cosine_spectrum: np.ndarray
    bond_cv: float
    source: str


def q_l(vectors: np.ndarray, ell: int = 4) -> float:
    vectors = np.asarray(vectors, dtype=float)
    norms = np.linalg.norm(vectors, axis=1)
    valid = norms > 1e-12
    vectors = vectors[valid]
    norms = norms[valid]
    if not len(vectors):
        return float("nan")
    unit = vectors / norms[:, None]
    theta = np.arccos(np.clip(unit[:, 2], -1.0, 1.0))
    phi = np.mod(np.arctan2(unit[:, 1], unit[:, 0]), 2 * np.pi)
    values = []
    for m in range(-ell, ell + 1):
        if _NEW_SPH_API:
            values.append(np.mean(_sph_harm_y(ell, m, theta, phi)))
        else:
            values.append(np.mean(_sph_harm(m, ell, phi, theta)))
    values = np.asarray(values, dtype=complex)
    return float(np.sqrt(4 * np.pi / (2 * ell + 1) * np.sum(np.abs(values) ** 2)))


def pairwise_cosine_spectrum(vectors: np.ndarray) -> np.ndarray:
    vectors = np.asarray(vectors, dtype=float)
    norms = np.linalg.norm(vectors, axis=1)
    unit = vectors / np.maximum(norms[:, None], 1e-12)
    values = [float(np.dot(unit[i], unit[j]))
              for i in range(len(unit)) for j in range(i + 1, len(unit))]
    return np.sort(np.asarray(values, dtype=float))


def feature_from_vectors(vectors: np.ndarray) -> tuple[float, np.ndarray, float]:
    vectors = np.asarray(vectors, dtype=float)
    distances = np.linalg.norm(vectors, axis=1)
    bond_cv = float(np.std(distances) / max(np.mean(distances), 1e-12))
    return q_l(vectors, 4), pairwise_cosine_spectrum(vectors), bond_cv


def frame_environment(frame: XYZFrame) -> tuple[np.ndarray, np.ndarray]:
    """Return the six-neighbour vectors and sorted Fe--C distances for one C."""
    if frame.lattice is None:
        raise ValueError(f"Missing lattice in frame {frame.index}")
    carbon = frame.positions[frame.symbols == "C"]
    iron = frame.positions[frame.symbols == "Fe"]
    if len(carbon) != 1:
        raise ValueError(f"Expected exactly one carbon in frame {frame.index}")
    if len(iron) < 7:
        raise ValueError(f"Expected at least seven Fe atoms in frame {frame.index}")
    vectors = minimum_image(iron - carbon[0], frame.lattice, frame.pbc)
    distances = np.linalg.norm(vectors, axis=1)
    order = np.argsort(distances)
    return vectors[order[:6]], distances[order]


def prototype_from_xyz(path: Path, name: str) -> GeometryPrototype:
    try:
        frame = next(iter_xyz(Path(path)))
    except StopIteration as exc:
        raise ValueError(f"Empty reference: {path}") from exc
    vectors, _ = frame_environment(frame)
    q4, cosine, bond_cv = feature_from_vectors(vectors)
    return GeometryPrototype(name, q4, cosine, bond_cv, str(Path(path)))


def geometry_scores(q4: float, cosine: np.ndarray, bond_cv: float,
                    prototypes: dict[str, GeometryPrototype],
                    q4_scale: float = 0.12, cosine_scale: float = 0.20,
                    bond_cv_scale: float = 0.10) -> tuple[float, float, float, float]:
    """Return O score, TP score, signed TP-vs-O coordinate and margin."""
    def score(prototype: GeometryPrototype) -> float:
        q_term = ((q4 - prototype.q4) / q4_scale) ** 2
        cosine_term = float(np.mean(((cosine - prototype.cosine_spectrum) / cosine_scale) ** 2))
        cv_term = ((bond_cv - prototype.bond_cv) / bond_cv_scale) ** 2
        return float(math.sqrt((q_term + cosine_term + cv_term) / 3.0))

    o_score = score(prototypes["O"])
    tp_score = score(prototypes["TP"])
    signed = (o_score - tp_score) / max(o_score + tp_score, 1e-12)
    return o_score, tp_score, signed, abs(signed)


def motif_from_composite(signed: float, margin: float, sixth_distance_A: float,
                         margin_threshold: float = 0.15,
                         max_sixth_distance_A: float = 3.2) -> str:
    if not (np.isfinite(signed) and np.isfinite(margin) and np.isfinite(sixth_distance_A)):
        return "UNKNOWN"
    if margin < margin_threshold or sixth_distance_A > max_sixth_distance_A:
        return "UNKNOWN"
    return "O_LIKE" if signed < 0 else "TP_LIKE"
