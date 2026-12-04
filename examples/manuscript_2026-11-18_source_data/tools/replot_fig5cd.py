#!/usr/bin/env python3
"""Replot manuscript Figure 5c and 5d from the shipped source tables.

5c: mean Fe-C distance of the n-th neighbour and the successive log gaps for
    all resolved CN7 configurations; the TP-CN7 subset is overlaid for contrast.
5d: empirical cumulative distribution of CN7 run duration in GS-NMD protocol
    time, for the continuous-CN7 definition (primary) and the state-segmented
    definition (software default).

Inputs are read from ./fig5 relative to this package; outputs go to ./figures.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
FIG5 = ROOT / "fig5"
OUT = ROOT / "figures"


def fig5c() -> Path:
    states = pd.read_csv(FIG5 / "fig5c_CN7_all_states_diagnostic.csv")
    tp = pd.read_csv(FIG5 / "fig5c_TP_CN7_geometry.csv").iloc[0]
    allrow = states.set_index("frame_state").loc["ALL_IDENTIFIED_CN7"]

    n = np.arange(5, 9)
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.2), constrained_layout=True)

    axes[0].plot(n, [allrow[f"d{i}_mean_A"] for i in n], "o-", color="#1f4e79",
                 label=f"all resolved CN7 (n = {int(allrow['frame_count']):,}); "
                       f"{100 * allrow['candidate_outer_le_2p8A_fraction']:.1f}% below 2.80 A")
    axes[0].plot(n, [tp[f"d{i}_mean_A"] for i in n], "s--", color="#c0504d", alpha=0.9,
                 label=f"TP-CN7 subset (n = {int(tp['frame_count']):,}); "
                       f"{100 * tp['candidate_outer_le_2p8A_fraction']:.1f}% below 2.80 A")
    axes[0].axhline(2.80, color="0.45", lw=1, ls=":")
    axes[0].text(5.05, 2.815, "2.80 A", color="0.35", fontsize=8, va="bottom")
    axes[0].set_xlabel("Neighbour index n")
    axes[0].set_ylabel("Mean Fe-C distance (A)")
    axes[0].set_xticks(n)
    axes[0].set_title("Seventh neighbour is a bounded shell")
    axes[0].legend(frameon=False, fontsize=8, loc="upper left")

    gaps = np.arange(5, 8)
    width = 0.38
    axes[1].bar(gaps - width / 2, [allrow[f"g{i}_mean"] for i in gaps], width,
                color="#1f4e79", label="all resolved CN7")
    axes[1].bar(gaps + width / 2, [tp[f"g{i}_mean"] for i in gaps], width,
                color="#c0504d", alpha=0.9, label="TP-CN7 subset")
    for i in gaps:
        axes[1].annotate(f"{allrow[f'g{i}_mean']:.3f}", (i - width / 2, allrow[f"g{i}_mean"]),
                         ha="center", va="bottom", fontsize=8)
    axes[1].set_xlabel("Gap after neighbour n")
    axes[1].set_ylabel(r"$\ln(d_{n+1}/d_n)$")
    axes[1].set_xticks(gaps)
    axes[1].set_title("Largest discontinuity at 7|8")
    axes[1].legend(frameon=False, fontsize=8, loc="upper left")

    OUT.mkdir(parents=True, exist_ok=True)
    out = OUT / "fig5c.png"
    fig.savefig(out, dpi=400, bbox_inches="tight")
    plt.close(fig)
    return out


def fig5d() -> Path:
    hist = pd.read_csv(FIG5 / "fig5d_CN7_run_histogram.csv")
    summary = pd.read_csv(FIG5 / "fig5d_CN7_all_states_diagnostic.csv")
    spec = {
        "CONTINUOUS_CN7": ("continuous CN7 episode (primary)", "#1f4e79", "-"),
        "POOLED_STATE_CN": ("segmented by frame state (software default)", "#c0504d", "--"),
    }

    fig, ax = plt.subplots(figsize=(6.4, 4.4), constrained_layout=True)
    for key, (label, colour, style) in spec.items():
        g = hist[hist.run_definition == key].sort_values("duration_ps")
        total = g.run_count.sum()
        cum = np.cumsum(g.run_count) / total
        ax.step(np.r_[0.01, g.duration_ps.values], np.r_[0.0, cum], where="post",
                color=colour, ls=style, lw=1.8,
                label=f"{label}, n = {int(total):,} runs")

    row = summary.set_index("state").loc["ALL_IDENTIFIED_CN7_CONTINUOUS"]
    for value in (row["median_duration_ps"], row["p90_duration_ps"], row["p99_duration_ps"]):
        ax.axvline(float(value), color="0.75", lw=0.8, ls=":")
    single = hist[hist.run_definition == "CONTINUOUS_CN7"]
    single_fraction = single.loc[single.duration_ps == 0.01, "run_count"].sum() / single.run_count.sum()
    ax.text(0.105, 0.34,
            f"single saved frame  {100 * single_fraction:.1f}%\n"
            f"median {float(row['median_duration_ps']):.2f} ps, "
            f"p90 {float(row['p90_duration_ps']):.2f} ps\n"
            f"p99 {float(row['p99_duration_ps']):.2f} ps, "
            f"max {float(row['max_duration_ps']):.2f} ps",
            fontsize=8, color="0.3", va="top", ha="left")

    ax.set_xscale("log")
    ax.set_xlim(0.009, 3.0)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("CN7 run duration, GS-NMD protocol time (ps)")
    ax.set_ylabel("Cumulative fraction of runs")
    ax.set_title("Over-coordination is transient on the saved-frame grid")
    ax.legend(frameon=False, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.17),
              ncol=1, handlelength=2.4)

    OUT.mkdir(parents=True, exist_ok=True)
    out = OUT / "fig5d.png"
    fig.savefig(out, dpi=400, bbox_inches="tight")
    plt.close(fig)
    return out


if __name__ == "__main__":
    for path in (fig5c(), fig5d()):
        print(f"[replot-fig5cd] wrote {path}")
