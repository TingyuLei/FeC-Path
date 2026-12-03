from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .provenance import write_json
from .science import VERSION


def _read(path: Path) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(path)
    return pd.read_csv(path, low_memory=False)


def _read_first(base: Path, names: tuple[str, ...]) -> pd.DataFrame:
    for name in names:
        path = base / name
        if path.is_file():
            return pd.read_csv(path, low_memory=False)
    raise FileNotFoundError(f"none of {names} found under {base}")


def collect_metrics(output_root: Path) -> dict[str, Any]:
    out = Path(output_root).resolve()
    mechanism = out / 'mechanism'
    non_otp = out / 'non_otp_structure'
    event_context = out / 'event_context'
    if not event_context.is_dir():
        event_context = out / 'non_o_tp_context'
    shape_macro = out / 'shape_macroepisodes'

    status = json.loads((mechanism / 'MECHANISM_STATUS.json').read_text(encoding='utf-8'))
    transition = _read(mechanism / 'STABLE_STATE_TRANSITION_SUMMARY.csv')
    mech = _read(mechanism / 'STABLE_PAIR_MECHANISM_CROSS_TABLE.csv')
    shell = _read(mechanism / 'SHELL_PHYSICALITY_GLOBAL.csv')
    frame_cn = _read(mechanism / 'FRAME_CLASS_BY_CN_GLOBAL.csv')
    other_reason = _read_first(mechanism, ('OTHER_REASON_SUMMARY.csv', 'NON_OTP_REASON_SUMMARY.csv'))

    metrics: dict[str, Any] = {
        'cases_complete': int(status['cases_complete']),
        'adjacent_stable_pairs': int(status['adjacent_stable_pairs_catalogued']),
        'legacy_events_reclassified': int(status['legacy_events_reclassified']),
        'event_exists_stable_pairs': int(transition['event_exists_count'].sum()),
        'event_exists_pairs_touching_OTHER': int(transition[transition['state_pair'].astype(str).str.contains('OTHER')]['event_exists_count'].sum()),
        'significant_motion_episodes': int(status['significant_motion_episodes']),
        'subsurface_frame_carbon_total': int(frame_cn['subsurface_frame_carbon_count'].sum()),
        'subsurface_OTHER_frames': int(other_reason['count'].sum()),
    }

    cn6 = mech[mech['geometric_gateway_family'] == 'CN6_FIRST']
    c6 = cn6.groupby('identity_family')['event_count'].sum()
    metrics.update({
        'cn6_first_events': int(cn6['event_count'].sum()),
        'cn6_same_core_reorientation_events': int(c6.get('SAME_CORE_REORIENTATION', 0)),
        'cn6_fe_exchange_events': int(c6.get('FE_EXCHANGE', 0)),
    })

    otp = mech[mech['state_pair'].isin(['O_TO_TP','TP_TO_O'])]
    gateways = otp.groupby('geometric_gateway_family')['event_count'].sum()
    metrics.update({
        'otp_event_exists': int(otp['event_count'].sum()),
        'otp_cn7_first': int(gateways.get('CN7_FIRST', 0)),
        'otp_cn6_first': int(gateways.get('CN6_FIRST', 0)),
        'otp_cn5_first': int(gateways.get('CN5_FIRST', 0)),
        'otp_no_path_frames': int(gateways.get('NO_PATH_FRAMES', 0)),
        'otp_no_clear': int(gateways.get('NO_CLEAR', 0)),
    })

    tp7 = shell[(shell['frame_state'] == 'TP') & (shell['shell_candidate_cn'] == 'CN7')]
    if len(tp7) == 1:
        row = tp7.iloc[0]
        metrics.update({
            'TP_CN7_outer_distance_mean_A': float(row['candidate_outer_distance_mean_A']),
            'TP_CN7_outer_le_2p8_fraction': float(row['candidate_outer_le_2p8A_fraction']),
            'TP_CN7_outer_le_3p0_fraction': float(row['candidate_outer_le_3p0A_fraction']),
            'TP_CN7_outer_le_3p2_fraction': float(row['candidate_outer_le_3p2A_fraction']),
        })

    if non_otp.is_dir():
        tc = _read(non_otp / 'NON_OTP_TRANSITION_CONTEXT.csv')
        cn7t = tc[tc['geometric_gateway_family'] == 'CN7_FIRST']
        fam = cn7t.groupby('identity_family')['event_count'].sum()
        metrics.update({
            'cn7_touching_OTHER_events': int(cn7t['event_count'].sum()),
            'cn7_touching_OTHER_preexisting_source_top7': int(fam.get('PREEXISTING_SOURCE_TOP7_NEIGHBOR', 0)),
            'cn7_touching_OTHER_true_fe_addition': int(fam.get('FE_ADDITION', 0)),
            'cn7_touching_OTHER_mixed_preexisting_addition': int(fam.get('MIXED_PREEXISTING_AND_FE_ADDITION', 0)),
        })

    if event_context.is_dir():
        ms = _read_first(event_context, ('OTHER_MOTION_COVERAGE_SUMMARY.csv', 'NON_OTP_MOTION_COVERAGE_SUMMARY.csv'))
        sm = ms[ms['scope'] == 'SUBSURFACE_MOTION'].set_index('metric')['count']
        metrics.update({
            'subsurface_motion_episodes': int(sm['episodes']),
            'covered_subsurface_motion_episodes': int(sm['stable_pair_overlap']),
            'uncovered_subsurface_motion_episodes': int(sm['not_stable_pair_overlap']),
            'subsurface_motion_contains_OTHER': int(sm['contains_OTHER']),
            'covered_subsurface_motion_contains_OTHER': int(sm['stable_pair_overlap_and_contains_OTHER']),
            'uncovered_subsurface_motion_contains_OTHER': int(sm['not_overlap_but_contains_OTHER']),
        })

    if shape_macro.is_dir():
        shape = _read(shape_macro / 'SHAPE_MAP_GLOBAL_AND_SURFACE.csv')
        g = shape[shape['scope'] == 'GLOBAL']
        def shape_value(group_type: str, group_name: str) -> float:
            x = g[(g['group_type'] == group_type) & (g['group_name'] == group_name)]
            return float(x.iloc[0]['case_median_of_lambda_medians']) if len(x) else np.nan
        metrics.update({
            'shape_O_lambda_case_median': shape_value('FRAME_STATE','O'),
            'shape_intermediate_lambda_case_median': shape_value('OTHER_REASON','Q4_INTERMEDIATE_BAND'),
            'shape_TP_like_OTHER_lambda_case_median': shape_value('OTHER_REASON','TP_LIKE_Q4__TP_TEMPLATE_RMS_FAIL'),
            'shape_TP_lambda_case_median': shape_value('FRAME_STATE','TP'),
            'shape_OTHER_CN6_lambda_case_median': shape_value('OTHER_SHELL','CN6'),
            'shape_OTHER_CN7_lambda_case_median': shape_value('OTHER_SHELL','CN7'),
        })
        seq = _read(shape_macro / 'OT_SEQUENCE_FOCUS_GLOBAL.csv')
        src = seq[seq['policy'] == 'SOURCE_HYSTERESIS']
        o2t = src[src['sequence_label'] == 'O_TO_OTHERSTAR_TO_TP']
        t2o = src[src['sequence_label'] == 'TP_TO_OTHERSTAR_TO_O']
        if len(o2t) and len(t2o):
            a, b = o2t.iloc[0], t2o.iloc[0]
            has_both = int(a['has_cn6_and_cn7_count'] + b['has_cn6_and_cn7_count'])
            consistent = int(a['direction_consistent_order_count'] + b['direction_consistent_order_count'])
            metrics.update({
                'source_policy_O_to_OTHERstar_to_TP': int(a['macroepisode_count']),
                'source_policy_TP_to_OTHERstar_to_O': int(b['macroepisode_count']),
                'source_policy_otp_macro_has_cn6_and_cn7': has_both,
                'source_policy_direction_consistent_cn6_cn7': consistent,
                'source_policy_direction_consistent_fraction': float(consistent / has_both) if has_both else np.nan,
            })

    return metrics


def run_frozen_reference_audit(output_root: Path, package_root: Path, outdir: Path | None = None) -> dict[str, Any]:
    output = Path(output_root).resolve()
    package = Path(package_root).resolve()
    reference = json.loads((package / 'references' / 'frozen' / 'scientific_reference.json').read_text(encoding='utf-8'))
    actual = collect_metrics(output)
    exact = reference['exact_integer_invariants']
    flt = reference['float_reference']

    checks = []
    for name, expected in exact.items():
        value = actual.get(name)
        checks.append({'name': name, 'kind': 'exact_integer', 'expected': expected, 'actual': value, 'pass': value == expected})
    for name, expected in flt.items():
        value = actual.get(name)
        # Shape and mean values can differ in the last few digits across library versions.
        tolerance = 5e-5 if 'lambda' in name or 'fraction' in name else 5e-4
        passed = value is not None and np.isfinite(value) and abs(float(value) - float(expected)) <= tolerance
        checks.append({'name': name, 'kind': 'float_tolerance', 'expected': expected, 'actual': value, 'tolerance': tolerance, 'pass': bool(passed)})

    # Scientific qualitative gates from production evidence.
    order_values = [
        actual.get('shape_O_lambda_case_median', np.nan),
        actual.get('shape_intermediate_lambda_case_median', np.nan),
        actual.get('shape_TP_like_OTHER_lambda_case_median', np.nan),
        actual.get('shape_TP_lambda_case_median', np.nan),
    ]
    checks.append({'name': 'shape_O_intermediate_TPlike_TP_order', 'kind': 'qualitative', 'actual': order_values, 'pass': bool(np.all(np.diff(order_values) > 0))})
    checks.append({'name': 'OTHER_CN7_more_TP_like_than_CN6', 'kind': 'qualitative', 'pass': bool(actual.get('shape_OTHER_CN7_lambda_case_median', -np.inf) > actual.get('shape_OTHER_CN6_lambda_case_median', np.inf))})
    checks.append({'name': 'OTP_CN7_not_mandatory', 'kind': 'qualitative', 'pass': bool(actual.get('otp_cn7_first', 0) < actual.get('otp_event_exists', 0))})
    checks.append({'name': 'CN6_not_equivalent_to_exchange', 'kind': 'qualitative', 'pass': bool(actual.get('cn6_same_core_reorientation_events', 0) > actual.get('cn6_fe_exchange_events', 0))})

    passed = all(c['pass'] for c in checks)
    result = {
        'software': f'FeC-Path {VERSION}',
        'audit': 'FROZEN_SCIENTIFIC_REFERENCE_REGRESSION',
        'pass': passed,
        'actual_metrics': actual,
        'checks': checks,
        'interpretation': 'PASS means the integrated software reproduces the frozen production analysis metrics; it does not turn rank-gap CN into a hard chemical coordination number.',
    }
    audit_dir = Path(outdir).resolve() if outdir else output / 'audit'
    audit_dir.mkdir(parents=True, exist_ok=True)
    write_json(audit_dir / 'scientific_reference_audit.json', result)
    table = pd.DataFrame(checks)
    table.to_csv(audit_dir / 'scientific_reference_audit.csv', index=False)
    md = ['# FeC-Path scientific-reference audit', '', f"**PASS: {passed}**", '']
    for c in checks:
        md.append(f"- {'PASS' if c['pass'] else 'FAIL'} — `{c['name']}`: expected `{c.get('expected','qualitative')}`, actual `{c.get('actual','')}`")
    (audit_dir / 'scientific_reference_audit.md').write_text('\n'.join(md) + '\n', encoding='utf-8')
    return result
