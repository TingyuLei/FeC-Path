from __future__ import annotations
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator
import numpy as np

LATTICE_RE = re.compile(r'Lattice\s*=\s*"([^"]+)"')
PBC_RE = re.compile(r'pbc\s*=\s*"([^"]+)"', re.I)
PROPERTIES_RE = re.compile(r'Properties\s*=\s*([^\s]+)', re.I)
TIME_RES = [
    re.compile(r'(?:time|Time|t)\s*=\s*"?([0-9eE+\-.]+)"?'),
    re.compile(r'([0-9eE+\-.]+)\s*ps', re.I),
]

@dataclass
class XYZFrame:
    index: int
    symbols: np.ndarray
    positions: np.ndarray
    lattice: np.ndarray | None
    pbc: tuple[bool, bool, bool]
    comment: str


def _property_offsets(comment: str) -> tuple[int, int]:
    m = PROPERTIES_RE.search(comment)
    if not m:
        return 0, 1
    schema = m.group(1).strip().strip('"').split(':')
    offset, species_col, pos_col = 0, None, None
    i = 0
    while i + 2 < len(schema):
        name = schema[i].strip().lower()
        try:
            count = int(schema[i + 2])
        except ValueError:
            break
        if name in {'species', 'element', 'symbol'}:
            species_col = offset
        if name in {'pos', 'position', 'positions'} and count >= 3:
            pos_col = offset
        offset += count
        i += 3
    return (0 if species_col is None else species_col,
            1 if pos_col is None else pos_col)


def parse_lattice(comment: str) -> np.ndarray | None:
    m = LATTICE_RE.search(comment)
    if not m:
        return None
    values = np.fromstring(m.group(1), sep=' ', dtype=float)
    return values.reshape(3, 3) if values.size == 9 else None


def parse_pbc(comment: str) -> tuple[bool, bool, bool]:
    m = PBC_RE.search(comment)
    if not m:
        return True, True, False
    vals = m.group(1).replace(',', ' ').split()
    if len(vals) != 3:
        return True, True, False
    return tuple(v.lower() in {'t','true','1','yes','y'} for v in vals)  # type: ignore


def parse_time_ps(comment: str, frame_index: int, default_dt_ps: float = 0.01) -> float:
    for pattern in TIME_RES:
        match = pattern.search(comment)
        if match:
            try:
                return float(match.group(1))
            except ValueError:
                continue
    return float(frame_index) * float(default_dt_ps)


def iter_xyz(path: Path) -> Iterator[XYZFrame]:
    with Path(path).open('rt', encoding='utf-8', errors='replace', buffering=1024*1024) as fh:
        frame = 0
        while True:
            line = fh.readline()
            while line and not line.strip():
                line = fh.readline()
            if not line:
                break
            n_atoms = int(line.strip())
            comment = fh.readline().rstrip('\n')
            sc, pc = _property_offsets(comment)
            symbols = np.empty(n_atoms, dtype='U4')
            positions = np.empty((n_atoms, 3), dtype=np.float64)
            for i in range(n_atoms):
                parts = fh.readline().split()
                if len(parts) <= max(sc, pc + 2):
                    raise ValueError(f'Malformed XYZ {path}, frame={frame}, atom={i}')
                symbols[i] = parts[sc]
                positions[i] = (float(parts[pc]), float(parts[pc+1]), float(parts[pc+2]))
            yield XYZFrame(frame, symbols, positions, parse_lattice(comment), parse_pbc(comment), comment)
            frame += 1


def read_first(path: Path) -> XYZFrame:
    try:
        return next(iter_xyz(path))
    except StopIteration as exc:
        raise ValueError(f'Empty XYZ: {path}') from exc
