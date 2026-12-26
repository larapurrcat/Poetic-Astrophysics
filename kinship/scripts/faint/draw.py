"""Draw the result of the search for faint second copies: how alike luck sounds, what luck and real copies reach, what we found.

usage: python draw.py DATA_DIR OUT.png      (DATA_DIR = kinship/data/faint)
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "vetting"))
from figure import BLUE, INK, MUTED, ORANGE, style  # same look as the vetting figure

GREY, LIGHT = "#5c5c5c", "#a6a6a6"


def one_to(x):
    """10^x as odds in words."""
    n = 10 ** abs(x)
    n = f"{float(f'{n:.2g}'):,.0f}" if n >= 10 else f"{n:.1f}".rstrip("0").rstrip(".")
    return f"1 to {n}" if x < 0 else f"{n} to 1"


def odds_axis(ax, low, high):
    ax.set_xlim(low, high)
    ticks = np.arange(np.ceil(low), high + 0.01, 1 if high - low < 9 else 2)
    ax.set_xticks(ticks, ["1 to 1" if t == 0 else f"1 to {10 ** -t:,.0f}" if t < 0 else f"{10 ** t:,.0f} to 1" for t in ticks])


def limits(ax, top):
    for x, label in ((-2, "Lead"), (0, "Strong")):
        ax.plot([x, x], [0, top], color=INK, lw=1.5, ls=(0, (4, 3)))
        ax.text(x + 0.08, top * 0.99, label, color=INK, va="top")


def main(data, out):
    shares = pd.read_csv(os.path.join(data, "alike.csv"))
    luck = pd.read_csv(os.path.join(data, "crowd.csv")).best
    real = pd.read_csv(os.path.join(data, "planted.csv"))
    pairs = pd.read_csv(os.path.join(data, "pairs.csv"))
    ours = pairs.log10_odds.max()

    fig, ax = plt.subplots(3, 1, figsize=(10, 14.2), gridspec_kw=dict(hspace=0.8, left=0.12, right=0.965, top=0.93, bottom=0.085))

    style(
        ax[0],
        "1. How alike does luck sound?",
        "Share of signals that match one of the 62 mergers at least this well",
        "Match with the predicted second copy (0 = as good as any template could be)",
        "Share of signals (%)",
    )
    for column, color, label, sub, at, side in (
        ("copies", BLUE, "Planted copies", "", -11.5, 1),
        ("heavy", GREY, "Luck, heavy mergers", "above 35 solar masses", -15.2, 1),
        ("light", LIGHT, "Luck, light mergers", "below 20 solar masses", -21.0, -1),
    ):
        y = 100 * shares[column]
        keep = y > 0
        ax[0].plot(shares.match[keep], y[keep], color=color, lw=2.5)
        k = int(np.argmin(np.abs(shares.match - at)))
        ax[0].annotate(label, (shares.match[k], y[k]), (12 * side, 4), textcoords="offset points", color=INK, fontweight="bold", ha="left" if side > 0 else "right")
        if sub:
            ax[0].annotate(sub, (shares.match[k], y[k]), (12 * side, -13), textcoords="offset points", color=MUTED, ha="left" if side > 0 else "right")
    ax[0].set_yscale("log")
    ax[0].set_ylim(0.01, 160)
    ax[0].set_yticks([0.01, 0.1, 1, 10, 100], ["0.01", "0.1", "1", "10", "100"])
    ax[0].minorticks_off()
    ax[0].set_xlim(-26, 0)

    low, high = np.floor(min(luck.quantile(0.002), real.log10_odds.quantile(0.02), ours)), 2.0
    edges = np.arange(low, high + 0.01, 0.2)
    n, _ = np.histogram(luck, edges)
    ax[1].bar(edges[:-1] + 0.1, n, width=0.176, color=GREY)
    style(
        ax[1],
        "2. What does luck give, and what did we find?",
        f"Best pair in each of {len(luck):,} mock searches without any second copy",
        "Odds of being a second copy",
        "Mock searches",
    )
    top = n.max() * 1.3
    ax[1].set_ylim(0, top)
    limits(ax[1], top)
    ax[1].axvline(ours, color=ORANGE, lw=2.5)
    share = 100 * np.mean(luck >= ours)
    right = ours < -3.4
    ax[1].text(ours + (0.1 if right else -0.1), top * 0.99, f"Our best pair, {one_to(ours)}", fontweight="bold", va="top", ha="left" if right else "right")
    ax[1].text(ours + (0.1 if right else -0.1), top * 0.885, f"{share:.0f}% of mock searches\nreach it or beat it", color=MUTED, va="top", ha="left" if right else "right", linespacing=1.35)
    odds_axis(ax[1], low, high)

    w = np.full(len(real), 100 / len(real))
    n, _ = np.histogram(real.log10_odds, edges, weights=w)
    ax[2].bar(edges[:-1] + 0.1, n, width=0.176, color=BLUE)
    style(
        ax[2],
        "3. How convincing would a real faint copy be?",
        "Planted copies with a signal-to-noise ratio of 7.5 to 10, at time gaps that galaxy lenses make",
        "Odds of being a second copy",
        "Planted copies (%)",
    )
    top = n.max() * 1.3
    ax[2].set_ylim(0, top)
    limits(ax[2], top)
    odds_axis(ax[2], low, high)
    fig.text(0.12, 0.018, "Data: LIGO, Virgo and KAGRA public releases (GWOSC, GWTC-2.1 to GWTC-6.0)", fontsize=11, color=MUTED)
    fig.savefig(out, dpi=200, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
