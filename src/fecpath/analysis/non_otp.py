from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd

from ..core.baseline import load_config
from ..core.topology import LABEL_OTHER
from ..core.common import CASES
from .event_context import other_reason_labels


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def _write_json(path: Path, data: Any) -> None:
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')


def _resolve_inputs(output: Path) -> dict[str, Path]:
    manifest = json.loads((output / 'RUN_MANIFEST.json').read_text(encoding='utf-8'))
    inputs = manifest.get('inputs', {})
    defaults = {
        'descriptor_dir': output / '01_fresh_descriptors',
        'sidecar_dir': output / '04_endpoint_core' / 'sidecars',
    }
    result: dict[str, Path] = {}
    for name, fallback in defaults.items():
        candidates: list[Path] = []
        raw = inputs.get(name)
        if raw:
            p = Path(raw)
            candidates.append(p)
            if not p.is_absolute():
                candidates.append(output / p)
        candidates.append(fallback)
        found = next((p.resolve() for p in candidates if p.is_dir()), None)
        if found is None:
            raise FileNotFoundError(f'{name} not found; checked {candidates}')
        result[name] = found
    return result


def _stats(values: np.ndarray) -> dict[str, float]:
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return {'mean': np.nan, 'p10': np.nan, 'median': np.nan, 'p90': np.nan}
    return {
        'mean': float(np.mean(x)),
        'p10': float(np.quantile(x, 0.10)),
        'median': float(np.median(x)),
        'p90': float(np.quantile(x, 0.90)),
    }


def run_non_otp_structure(
    output_root: Path,
    package_root: Path,
    outdir: Path | None = None,
    overwrite: bool = True,
    frame_sample_max_per_case: int = 5000,
) -> dict[str, Any]:
    """Read-only characterization of the frozen computational OTHER class.

    The computational state label remains OTHER.  This layer only characterizes
    resolved non-O/non-TP six-Fe-core configurations; it never relabels frames.
    """
    output = Path(output_root).resolve()
    package = Path(package_root).resolve()
    mechanism = output / 'mechanism'
    if not mechanism.is_dir():
        raise FileNotFoundError(mechanism)
    out = Path(outdir).resolve() if outdir is not None else output / 'non_otp_structure'
    if out.exists():
        if overwrite:
            shutil.rmtree(out)
        elif any(out.iterdir()):
            raise FileExistsError(out)
    out.mkdir(parents=True, exist_ok=True)

    config = load_config(package)
    manifest = json.loads((output / 'RUN_MANIFEST.json').read_text(encoding='utf-8'))
    calibration = manifest.get('calibration')
    if not isinstance(calibration, dict):
        raise KeyError('RUN_MANIFEST.json missing calibration')
    paths = _resolve_inputs(output)
    depth_threshold = float(config['kinetics']['primary_threshold_layers'])

    descriptor_rows: list[dict[str, Any]] = []
    case_rows: list[dict[str, Any]] = []
    sample_rows: list[dict[str, Any]] = []
    total_other = 0
    total_unassigned = 0

    for case_idx, (surface, replicate) in enumerate(CASES, start=1):
        print(f'[NON-OTP] case {case_idx:02d}/30 {surface} {replicate}', flush=True)
        descriptor = paths['descriptor_dir'] / f'{surface}__{replicate}.h5'
        sidecar = paths['sidecar_dir'] / f'{surface}__{replicate}__core_topology.h5'
        if not descriptor.is_file() or not sidecar.is_file():
            raise FileNotFoundError(f'Missing {descriptor} or {sidecar}')
        with h5py.File(descriptor, 'r') as hd, h5py.File(sidecar, 'r') as hs:
            depth = np.asarray(hd['depth_layers'][:], dtype=np.float32)
            distances = np.asarray(hd['neighbor_distances_A'][:, :, :8], dtype=np.float32)
            frame_class = np.asarray(hs['endpoint_frame_class'][:], dtype=np.int8)
            shell_cn = np.asarray(hs['shell_candidate_cn'][:], dtype=np.int8)
            dominance = np.asarray(hs['shell_gap_dominance'][:], dtype=np.float32)
            q4 = np.asarray(hs['q4_selected_six_core'][:], dtype=np.float32)
            o_rms = np.asarray(hs['o_template_rms'][:], dtype=np.float32)
            tp_rms = np.asarray(hs['tp_template_rms'][:], dtype=np.float32)

        subsurface = np.isfinite(depth) & (depth >= depth_threshold - 1e-12)
        reason = other_reason_labels(frame_class, q4, o_rms, tp_rms, calibration)
        other = subsurface & (frame_class == int(LABEL_OTHER))
        n_other = int(np.count_nonzero(other))
        n_unassigned = int(np.count_nonzero(other & (reason == 'OTHER_REASON_UNASSIGNED')))
        total_other += n_other
        total_unassigned += n_unassigned
        case_rows.append({
            'surface': surface,
            'replicate': replicate,
            'subsurface_other_frames': n_other,
            'unassigned_reason_frames': n_unassigned,
            'reason_partition_complete': n_unassigned == 0,
        })

        reasons = sorted(set(map(str, np.unique(reason[other])))) if n_other else []
        for rsn in reasons:
            for cn in (0, 5, 6, 7):
                mask = other & (reason == rsn) & (shell_cn == cn)
                n = int(np.count_nonzero(mask))
                if n == 0:
                    continue
                q = _stats(q4[mask]); oo = _stats(o_rms[mask]); tt = _stats(tp_rms[mask])
                delta = _stats(tp_rms[mask] - o_rms[mask])
                row = {
                    'surface': surface,
                    'replicate': replicate,
                    'other_reason': rsn,
                    'shell_candidate_cn': f'CN{cn}' if cn in (5, 6, 7) else 'CN_UNRESOLVED',
                    'frame_count': n,
                    'q4_mean': q['mean'], 'q4_p10': q['p10'], 'q4_median': q['median'], 'q4_p90': q['p90'],
                    'o_template_rms_mean_A': oo['mean'], 'o_template_rms_median_A': oo['median'],
                    'tp_template_rms_mean_A': tt['mean'], 'tp_template_rms_median_A': tt['median'],
                    'tp_minus_o_rms_mean_A': delta['mean'], 'tp_minus_o_rms_median_A': delta['median'],
                    'shell_gap_dominance_mean': float(np.nanmean(dominance[mask])),
                    'd5_mean_A': float(np.nanmean(distances[:, :, 4][mask])),
                    'd6_mean_A': float(np.nanmean(distances[:, :, 5][mask])),
                    'd7_mean_A': float(np.nanmean(distances[:, :, 6][mask])),
                    'd8_mean_A': float(np.nanmean(distances[:, :, 7][mask])),
                }
                descriptor_rows.append(row)

        # Deterministic diagnostic sample; not used for counts or scientific gates.
        coords = np.argwhere(other)
        if len(coords):
            take = np.linspace(0, len(coords) - 1, min(frame_sample_max_per_case, len(coords)), dtype=int)
            for k in take:
                frame, carbon = map(int, coords[k])
                sample_rows.append({
                    'surface': surface, 'replicate': replicate,
                    'frame': frame, 'carbon_local_index': carbon,
                    'other_reason': str(reason[frame, carbon]),
                    'shell_candidate_cn': f'CN{int(shell_cn[frame, carbon])}' if int(shell_cn[frame, carbon]) in (5,6,7) else 'CN_UNRESOLVED',
                    'q4': float(q4[frame, carbon]),
                    'o_template_rms_A': float(o_rms[frame, carbon]),
                    'tp_template_rms_A': float(tp_rms[frame, carbon]),
                    'shell_gap_dominance': float(dominance[frame, carbon]),
                    'd5_A': float(distances[frame, carbon, 4]),
                    'd6_A': float(distances[frame, carbon, 5]),
                    'd7_A': float(distances[frame, carbon, 6]),
                    'd8_A': float(distances[frame, carbon, 7]),
                })

    desc = pd.DataFrame(descriptor_rows)
    cases = pd.DataFrame(case_rows)
    desc.to_csv(out / 'NON_OTP_DESCRIPTOR_BY_CASE_REASON_CN.csv', index=False)
    cases.to_csv(out / 'NON_OTP_CASE_INTEGRITY.csv', index=False)
    pd.DataFrame(sample_rows).to_csv(out / 'NON_OTP_FRAME_SAMPLE_MECHANISM.csv.gz', index=False, compression='gzip')

    if not desc.empty:
        reason_surface = desc.groupby(['surface','other_reason'], as_index=False)['frame_count'].sum()
        reason_surface['fraction_within_surface_OTHER'] = reason_surface.groupby('surface')['frame_count'].transform(lambda s: s / s.sum())
        shell_surface = desc.groupby(['surface','shell_candidate_cn'], as_index=False)['frame_count'].sum()
        shell_surface['fraction_within_surface_OTHER'] = shell_surface.groupby('surface')['frame_count'].transform(lambda s: s / s.sum())
    else:
        reason_surface = pd.DataFrame(columns=['surface','other_reason','frame_count','fraction_within_surface_OTHER'])
        shell_surface = pd.DataFrame(columns=['surface','shell_candidate_cn','frame_count','fraction_within_surface_OTHER'])
    reason_surface.to_csv(out / 'NON_OTP_REASON_BY_SURFACE.csv', index=False)
    shell_surface.to_csv(out / 'NON_OTP_SHELL_BY_SURFACE.csv', index=False)

    mech_surface_path = mechanism / 'STABLE_PAIR_MECHANISM_BY_SURFACE.csv'
    if mech_surface_path.is_file():
        mech = pd.read_csv(mech_surface_path, low_memory=False)
        touch = mech[mech['state_pair'].astype(str).str.contains('OTHER')].copy()
        # Preserve the NON_OTP transition-context schema.
        if 'event_count' not in touch.columns:
            raise KeyError('STABLE_PAIR_MECHANISM_BY_SURFACE.csv missing event_count')
        keep = [c for c in ['surface','state_pair','geometric_gateway_family','identity_family','event_count','subsurface_event_count','primary_pair_quality_count'] if c in touch.columns]
        touch[keep].to_csv(out / 'NON_OTP_TRANSITION_CONTEXT.csv', index=False)
    else:
        touch = pd.DataFrame()
        pd.DataFrame(columns=['surface','state_pair','geometric_gateway_family','identity_family','event_count']).to_csv(out / 'NON_OTP_TRANSITION_CONTEXT.csv', index=False)

    other_summary = pd.read_csv(mechanism / 'OTHER_REASON_SUMMARY.csv')
    expected_other = int(other_summary['count'].sum())
    transition = pd.read_csv(mechanism / 'STABLE_STATE_TRANSITION_SUMMARY.csv')
    touching_event_exists = int(transition[transition['state_pair'].astype(str).str.contains('OTHER')]['event_exists_count'].sum())

    status = {
        'analysis': 'NON_OTP_STRUCTURE_CHARACTERIZATION',
        'lineage': 'integrated validated analysis layer',
        'policy': 'DIAGNOSTIC_ONLY_NO_RELABELING_NO_FORCED_CLUSTERING',
        'definition': 'OTHER means resolved non-O/non-TP local six-Fe-core geometry under the frozen classifier; manuscript term: resolved non-O/TP distorted CFe6 configurations',
        'cases_complete': int(len(cases)),
        'cases_expected': 30,
        'subsurface_OTHER_frames_recounted': int(total_other),
        'subsurface_OTHER_frames_from_mechanism_summary': int(expected_other),
        'other_frame_count_matches_mechanism_summary': bool(total_other == expected_other),
        'unassigned_reason_frames': int(total_unassigned),
        'reason_partition_complete': bool(total_unassigned == 0),
        'event_exists_pairs_touching_OTHER': touching_event_exists,
        'frame_sample_max_per_case': int(frame_sample_max_per_case),
        'scientific_interpretation_gate': 'Do not promote OTHER to a single new site or metastable state. Interpret subtypes only with descriptor, residence, sequence, motion and facet evidence.',
    }
    _write_json(out / 'NON_OTP_STATUS.json', status)
    (out / 'README_NON_OTP_STRUCTURE.md').write_text(
        '# Integrated non-O/TP structure characterization\n\n'
        'This is a read-only layer. The computational label remains `OTHER`. In manuscript prose, '
        '`OTHER` denotes resolved non-O/TP distorted CFe6 configurations. It is not a chemical state name, '
        'not a new site, and not an algorithm-failure bin.\n', encoding='utf-8')

    hashes = {}
    for p in sorted(out.iterdir()):
        if p.is_file() and p.name != 'NON_OTP_SHA256_MANIFEST.json':
            hashes[p.name] = {'sha256': _sha256(p), 'size_bytes': p.stat().st_size}
    _write_json(out / 'NON_OTP_SHA256_MANIFEST.json', hashes)
    print(json.dumps(status, indent=2, ensure_ascii=False), flush=True)
    return status
