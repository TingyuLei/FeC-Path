#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SURFACES = ['Fe100', 'Fe110', 'Fe111', 'Fe211', 'Fe310']
SURFACE_LABEL = {
    'Fe100': 'Fe(100)',
    'Fe110': 'Fe(110)',
    'Fe111': 'Fe(111)',
    'Fe211': 'Fe(211)',
    'Fe310': 'Fe(310)',
}

ALL_FIGURES = [
    'Baseline_K1_facet_kinetics', 'Baseline_K2_depth_sensitivity',
    'Baseline_E1_endpoint_population', 'Baseline_E2_endpoint_confidence',
    'Baseline_S1_reference_calibration', 'Baseline_S2_registration_sensitivity',
    'Fig1_state_space', 'Fig2_TP_shell_physicality', 'Fig3_event_network',
    'Fig4_CN6_identity', 'Fig5_CN7_identity_context', 'Fig6_subsurface_motion_coverage',
    'Fig7_OTP_shape_map', 'Fig8_CN_order_sensitivity',
]


def _find_file(root: Path, rels: list[str]) -> Path:
    for rel in rels:
        p = root / rel
        if p.is_file():
            return p
    raise FileNotFoundError(f'None of the candidate files exist under {root}: {rels}')


def _save(fig, out: Path, dpi: int = 600) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=dpi, bbox_inches='tight')
    plt.close(fig)


def plot_baseline_k1(root: Path, out: Path):
    subset = pd.read_csv(_find_file(root, ['diagnostic_baseline/source_tables/K1_current_penetration.csv', 'source_data/diagnostic_baseline/K1_current_penetration.csv']))
    rmst = pd.read_csv(_find_file(root, ['diagnostic_baseline/source_tables/K1_RMST.csv', 'source_data/diagnostic_baseline/K1_RMST.csv']))
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5), constrained_layout=True)
    for surf in SURFACES:
        g = subset[subset['surface'] == surf].sort_values('time_ps')
        if g.empty:
            continue
        axes[0].plot(g['time_ps'], g['replicate_mean'], label=SURFACE_LABEL[surf])
        if {'replicate_ci95_low', 'replicate_ci95_high'}.issubset(g.columns):
            axes[0].fill_between(g['time_ps'], g['replicate_ci95_low'], g['replicate_ci95_high'], alpha=0.15)
    axes[0].set_xlabel('Protocol time (ps)')
    axes[0].set_ylabel('Current subsurface carbon fraction')
    axes[0].set_title('Facet-dependent carburization')
    axes[0].set_ylim(0, 1)
    axes[0].legend(frameon=False, fontsize=8)
    order = {s: i for i, s in enumerate(SURFACES)}
    rmst['order'] = rmst['surface'].map(order)
    rmst = rmst.sort_values('order')
    x = np.arange(len(rmst))
    y = rmst['replicate_mean'].to_numpy(float)
    low_col = 'bootstrap_ci95_low' if 'bootstrap_ci95_low' in rmst.columns else 'replicate_ci95_low'
    high_col = 'bootstrap_ci95_high' if 'bootstrap_ci95_high' in rmst.columns else 'replicate_ci95_high'
    if low_col in rmst.columns and high_col in rmst.columns:
        low = y - rmst[low_col].to_numpy(float)
        high = rmst[high_col].to_numpy(float) - y
        axes[1].errorbar(x, y, yerr=np.vstack([low, high]), fmt='o', capsize=4)
    else:
        axes[1].plot(x, y, marker='o', linestyle='none')
    axes[1].set_xticks(x, [SURFACE_LABEL.get(s, s) for s in rmst['surface']], rotation=20)
    axes[1].set_ylabel('Restricted mean first-passage time (ps)')
    axes[1].set_title('Sustained subsurface first passage')
    _save(fig, out)


def plot_baseline_k2(root: Path, out: Path):
    depth = pd.read_csv(_find_file(root, ['diagnostic_baseline/source_tables/K2_depth_threshold_sensitivity.csv', 'source_data/diagnostic_baseline/K2_depth_threshold_sensitivity.csv']))
    fig, ax = plt.subplots(figsize=(7.5, 4.8), constrained_layout=True)
    for surf in SURFACES:
        g = depth[depth['surface'] == surf].sort_values('threshold_layers')
        if g.empty:
            continue
        ax.plot(g['threshold_layers'], g['mean_rmst_ps'], marker='o', label=SURFACE_LABEL[surf])
    ax.set_xlabel('Subsurface depth threshold (Fe layers)')
    ax.set_ylabel('Mean RMST (ps)')
    ax.set_title('Depth-threshold sensitivity of carburization kinetics')
    ax.legend(frameon=False, fontsize=8)
    _save(fig, out)


def plot_baseline_e1(root: Path, out: Path):
    endpoint = pd.read_csv(_find_file(root, ['diagnostic_baseline/source_tables/E1_endpoint_population.csv', 'source_data/diagnostic_baseline/E1_endpoint_population.csv']))
    metrics = [
        ('stable_O_fraction_among_subsurface_carbon', 'O'),
        ('stable_TP_fraction_among_subsurface_carbon', 'TP'),
        ('stable_OTHER_fraction_among_subsurface_carbon', 'Non-O/TP type'),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.0), sharey=True, constrained_layout=True)
    for ax, (metric, title) in zip(axes, metrics):
        for surf in SURFACES:
            g = endpoint[(endpoint['metric'] == metric) & (endpoint['surface'] == surf)].sort_values('time_ps')
            if not g.empty:
                ax.plot(g['time_ps'], g['replicate_mean'], label=SURFACE_LABEL[surf])
        ax.set_xlabel('Protocol time (ps)')
        ax.set_title(title)
        ax.set_ylim(0, 1)
    axes[0].set_ylabel('Fraction among current subsurface carbon')
    axes[-1].legend(frameon=False, fontsize=7)
    _save(fig, out)


def plot_baseline_e2(root: Path, out: Path):
    recon = pd.read_csv(_find_file(root, ['diagnostic_baseline/source_tables/E2_endpoint_confidence_events.csv', 'source_data/diagnostic_baseline/E2_endpoint_confidence_events.csv']))
    status_counts = pd.read_csv(_find_file(root, ['diagnostic_baseline/source_tables/E2_endpoint_direction_status.csv', 'source_data/diagnostic_baseline/E2_endpoint_direction_status.csv']))
    tiers = ['WEAK', 'MODERATE', 'STRONG']
    matrix = (
        recon.groupby(['source_confidence', 'destination_confidence'])
        .size()
        .reindex(pd.MultiIndex.from_product([tiers, tiers]), fill_value=0)
        .unstack(fill_value=0)
    )
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.8), gridspec_kw={'width_ratios': [1.0, 1.08]}, constrained_layout=True)
    im = axes[0].imshow(matrix.to_numpy(float), aspect='auto')
    axes[0].set_xticks(np.arange(3), tiers)
    axes[0].set_yticks(np.arange(3), tiers)
    axes[0].set_xlabel('Destination confidence')
    axes[0].set_ylabel('Source confidence')
    axes[0].set_title('O<->TP endpoint-confidence matrix')
    for i in range(3):
        for j in range(3):
            axes[0].text(j, i, str(int(matrix.iloc[i, j])), ha='center', va='center', fontsize=8)
    cbar = fig.colorbar(im, ax=axes[0], fraction=0.045, pad=0.03, shrink=0.92)
    cbar.set_label('Event count', rotation=90)
    contexts = ['O_TO_TP_RECONSTRUCTION', 'TP_TO_O_RECONSTRUCTION']
    x = np.arange(len(contexts))
    confirmed, provisional = [], []
    for ctx in contexts:
        g = status_counts[status_counts['event_context_original'] == ctx]
        confirmed.append(int(g.loc[g['direction_status'] == 'ENDPOINT_DIRECTION_CONFIRMED', 'event_count'].sum()))
        provisional.append(int(g.loc[g['direction_status'] == 'ENDPOINT_DIRECTION_PROVISIONAL', 'event_count'].sum()))
    axes[1].bar(x, confirmed, label='Confirmed')
    axes[1].bar(x, provisional, bottom=confirmed, label='Provisional')
    axes[1].set_xticks(x, ['O -> TP', 'TP -> O'])
    axes[1].set_ylabel('Event count')
    axes[1].set_title('Independent endpoint-direction quality')
    axes[1].legend(frameon=False)
    _save(fig, out)


def plot_baseline_s1(root: Path, out: Path):
    ref = pd.read_csv(_find_file(root, ['diagnostic_baseline/source_tables/S1_reference_calibration.csv', 'source_data/diagnostic_baseline/S1_reference_calibration.csv']))
    files = list(ref['file'].dropna().astype(str).unique())
    fig, axes = plt.subplots(1, max(1, len(files)), figsize=(5.2 * max(1, len(files)), 4.2), constrained_layout=True)
    if len(files) == 1:
        axes = [axes]
    for ax, filename in zip(axes, files):
        g = ref[ref['file'].astype(str) == filename].sort_values('frame')
        ax.plot(g['frame'], g['q4_nearest_six'], marker='o')
        ax2 = ax.twinx()
        ax2.step(g['frame'], g['shell_candidate_cn'], where='mid')
        ax.set_xlabel('Reference structure index')
        ax.set_ylabel('Six-Fe core Q4')
        ax2.set_ylabel('Shell candidate CN')
        ax.set_title(filename)
    _save(fig, out)


def plot_baseline_s2(root: Path, out: Path):
    reg = pd.read_csv(_find_file(root, ['diagnostic_baseline/source_tables/S2_registration_sensitivity.csv', 'source_data/diagnostic_baseline/S2_registration_sensitivity.csv']))
    grouped = reg.groupby(['surface', 'endpoint_fit_ok_fraction_threshold', 'endpoint_fit_rms_max_A'], as_index=False)['total_subsurface_count'].sum()
    grouped['setting'] = grouped['endpoint_fit_ok_fraction_threshold'].map(lambda x: f'{x:.2f}') + ' / ' + grouped['endpoint_fit_rms_max_A'].map(lambda x: f'{x:.2f}')
    settings = list(dict.fromkeys(grouped.sort_values(['endpoint_fit_ok_fraction_threshold', 'endpoint_fit_rms_max_A'])['setting'].tolist()))
    fig, ax = plt.subplots(figsize=(9.3, 4.9), constrained_layout=True)
    for surf in SURFACES:
        g = grouped[grouped['surface'] == surf].copy()
        values = []
        for setting in settings:
            s = g[g['setting'] == setting]
            values.append(float(s['total_subsurface_count'].iloc[0]) if len(s) else np.nan)
        ax.plot(np.arange(len(settings)), values, marker='o', label=SURFACE_LABEL[surf])
    ax.set_xticks(np.arange(len(settings)), settings, rotation=35, ha='right')
    ax.set_xlabel('Endpoint fit-fraction / fit-RMS setting')
    ax.set_ylabel('Subsurface registration-qualified event count')
    ax.set_title('Registration sensitivity (report-only quality diagnostic)')
    ax.legend(frameon=False, fontsize=8)
    _save(fig, out)


def plot_fig1(root: Path, out: Path):
    state = pd.read_csv(_find_file(root, ['diagnostic_mechanism/source_tables/Fig1_state_space.csv', 'source_data/diagnostic_mechanism/Fig1_state_space.csv']))
    fig, ax = plt.subplots(figsize=(7.0, 4.5), constrained_layout=True)
    ax.bar(state['plot_label'], state['fraction'] * 100)
    ax.set_ylabel('Fraction of subsurface frame-carbon (%)')
    ax.set_title('Frame-level local CFe6 structural-state space')
    ax.set_ylim(0, max(45, float(state['fraction'].max() * 110)))
    ax.tick_params(axis='x', rotation=15)
    for i, y in enumerate(state['fraction'] * 100):
        ax.text(i, y + 0.8, f'{y:.1f}%', ha='center', va='bottom', fontsize=9)
    _save(fig, out)


def plot_fig2(root: Path, out: Path):
    tp = pd.read_csv(_find_file(root, ['diagnostic_mechanism/source_tables/Fig2_TP_shell_physicality.csv', 'source_data/diagnostic_mechanism/Fig2_TP_shell_physicality.csv']))
    cutcols = [('2.8 A', 'candidate_outer_le_2p8A_fraction'), ('3.0 A', 'candidate_outer_le_3p0A_fraction'), ('3.2 A', 'candidate_outer_le_3p2A_fraction')]
    x = np.arange(len(cutcols))
    width = 0.36
    fig, ax = plt.subplots(figsize=(7.0, 4.5), constrained_layout=True)
    for j, cn in enumerate(['CN6', 'CN7']):
        row = tp[tp['shell_candidate_cn'] == cn].iloc[0]
        vals = [float(row[c]) * 100 for _, c in cutcols]
        ax.bar(x + (j - 0.5) * width, vals, width=width, label=f'{cn} candidate')
    ax.set_xticks(x, [a for a, _ in cutcols])
    ax.set_ylabel('Candidate outer Fe within cutoff (%)')
    ax.set_title('TP shell-candidate physicality sensitivity')
    ax.set_ylim(0, 105)
    ax.legend(frameon=False)
    _save(fig, out)


def plot_fig3(root: Path, out: Path):
    ev = pd.read_csv(_find_file(root, ['diagnostic_mechanism/source_tables/Fig3_event_network.csv', 'source_data/diagnostic_mechanism/Fig3_event_network.csv']))
    fig, ax = plt.subplots(figsize=(7.5, 5.0), constrained_layout=True)
    ax.barh(ev['state_pair'].str.replace('_TO_', ' -> ', regex=False), ev['event_exists_count'])
    ax.set_xlabel('Event-exists adjacent stable-state pairs')
    ax.set_title('Stable-state event network')
    _save(fig, out)


def plot_fig4(root: Path, out: Path):
    cn6 = pd.read_csv(_find_file(root, ['diagnostic_mechanism/source_tables/Fig4_CN6_identity.csv', 'source_data/diagnostic_mechanism/Fig4_CN6_identity.csv']))
    fig, ax = plt.subplots(figsize=(7.5, 4.5), constrained_layout=True)
    ax.bar(cn6['identity_family'].str.replace('_', '\n'), cn6['fraction'] * 100)
    ax.set_ylabel('Fraction of CN6-first events (%)')
    ax.set_title('CN6 shell geometry is not equivalent to Fe exchange')
    ax.tick_params(axis='x', labelsize=8)
    _save(fig, out)


def plot_fig5(root: Path, out: Path):
    cn7 = pd.read_csv(_find_file(root, ['diagnostic_mechanism/source_tables/Fig5_CN7_identity_context.csv', 'source_data/diagnostic_mechanism/Fig5_CN7_identity_context.csv']))
    names = cn7['identity_family'].str.replace('PREEXISTING_SOURCE_TOP7_NEIGHBOR', 'PREEXISTING\nSOURCE-TOP7', regex=False).str.replace('_', '\n')
    fig, ax = plt.subplots(figsize=(8.0, 4.8), constrained_layout=True)
    ax.bar(names, cn7['fraction'] * 100)
    ax.set_ylabel('Fraction of CN7-first events touching Non-O/TP type (%)')
    ax.set_title('CN7 Fe identity after source-nearest7 context correction')
    ax.tick_params(axis='x', labelsize=7)
    _save(fig, out)


def plot_fig6(root: Path, out: Path):
    covout = pd.read_csv(_find_file(root, ['diagnostic_mechanism/source_tables/Fig6_subsurface_motion_coverage.csv', 'source_data/diagnostic_mechanism/Fig6_subsurface_motion_coverage.csv']))
    fig, ax = plt.subplots(figsize=(7.0, 4.5), constrained_layout=True)
    ax.bar(covout['surface'], covout['covered_fraction'] * 100)
    ax.set_ylabel('Subsurface significant-motion coverage (%)')
    ax.set_title('Stable-pair framework coverage by facet')
    ax.set_ylim(0, 100)
    for i, y in enumerate(covout['covered_fraction'] * 100):
        ax.text(i, y + 1.0, f'{y:.1f}%', ha='center', fontsize=8)
    _save(fig, out)


def plot_fig7(root: Path, out: Path):
    selected = pd.read_csv(_find_file(root, ['diagnostic_mechanism/source_tables/Fig7_OTP_shape_map.csv', 'source_data/diagnostic_mechanism/Fig7_OTP_shape_map.csv']))
    fig, ax = plt.subplots(figsize=(7.0, 5.0), constrained_layout=True)
    ax.scatter(selected['case_median_of_lambda_medians'], selected['case_median_of_offpath_medians'], s=55)
    for _, row in selected.iterrows():
        ax.annotate(row['plot_label'], (row['case_median_of_lambda_medians'], row['case_median_of_offpath_medians']), xytext=(5, 5), textcoords='offset points', fontsize=8)
    ax.set_xlabel('lambda_OTP (0 = O template, 1 = TP template)')
    ax.set_ylabel('Off-path RMS in calibrated template space')
    ax.set_title('O-TP structural ordering and off-path distortion')
    _save(fig, out)


def plot_fig8(root: Path, out: Path):
    sens = pd.read_csv(_find_file(root, ['diagnostic_mechanism/source_tables/Fig8_CN_order_sensitivity.csv', 'source_data/diagnostic_mechanism/Fig8_CN_order_sensitivity.csv']))
    fig, ax = plt.subplots(figsize=(8.0, 4.5), constrained_layout=True)
    ax.plot(np.arange(len(sens)), sens['fraction'] * 100, marker='o')
    ax.axhline(50, linewidth=1, linestyle='--')
    ax.set_xticks(np.arange(len(sens)), ['0.02', '0.05', '0.10', '0.20', '0.50', 'Unlimited'])
    ax.set_xlabel('NO_STABLE_RUN bridge policy (ps)')
    ax.set_ylabel('Direction-consistent CN6/CN7 ordering (%)')
    ax.set_title('CN6-to-CN7 toward TP is a modest statistical tendency')
    ax.set_ylim(45, 65)
    _save(fig, out)


PLOTTERS = {
    'Baseline_K1_facet_kinetics': plot_baseline_k1,
    'Baseline_K2_depth_sensitivity': plot_baseline_k2,
    'Baseline_E1_endpoint_population': plot_baseline_e1,
    'Baseline_E2_endpoint_confidence': plot_baseline_e2,
    'Baseline_S1_reference_calibration': plot_baseline_s1,
    'Baseline_S2_registration_sensitivity': plot_baseline_s2,
    'Fig1_state_space': plot_fig1,
    'Fig2_TP_shell_physicality': plot_fig2,
    'Fig3_event_network': plot_fig3,
    'Fig4_CN6_identity': plot_fig4,
    'Fig5_CN7_identity_context': plot_fig5,
    'Fig6_subsurface_motion_coverage': plot_fig6,
    'Fig7_OTP_shape_map': plot_fig7,
    'Fig8_CN_order_sensitivity': plot_fig8,
}


def main():
    ap = argparse.ArgumentParser(description='Replot FeC-Path PNG figures from exported source-data CSV files.')
    ap.add_argument('--source-root', default='.', help='Root directory containing either figures/{diagnostic_baseline,diagnostic_mechanism}/source_tables or source_data/{diagnostic_baseline,diagnostic_mechanism}')
    ap.add_argument('--figure', default='ALL', choices=['ALL'] + ALL_FIGURES, help='Figure ID to regenerate')
    ap.add_argument('--outdir', default='replotted_png', help='Output directory for regenerated PNG files')
    args = ap.parse_args()

    root = Path(args.source_root).resolve()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    figures = ALL_FIGURES if args.figure == 'ALL' else [args.figure]
    for fig_id in figures:
        out = outdir / f'{fig_id}.png'
        PLOTTERS[fig_id](root, out)
        print(f'[replot] wrote {out}')


if __name__ == '__main__':
    main()
