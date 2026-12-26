"""Draw the three checks that settled the vetting of GW250906 + GW250917: crowd, tempo and twist.

usage: python figure.py DATA_DIR OUT.png      (DATA_DIR = kinship/data/vetting)
"""

import csv, json, os, sys
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, INK, MUTED, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update(
    {
        "font.family": ["Inter", "Liberation Sans", "DejaVu Sans"],
        "font.size": 13,
        "text.color": INK,
        "axes.edgecolor": "#cccccc",
        "axes.labelcolor": MUTED,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.linewidth": 1,
    }
)


def style(ax, title, sub, xlabel, ylabel):
    ax.set_title(title, loc="left", fontsize=18, fontweight="bold", color=INK, pad=38)
    ax.text(0, 1.035, sub, transform=ax.transAxes, fontsize=13, color=MUTED, va="bottom")
    ax.set_xlabel(xlabel, labelpad=8)
    ax.set_ylabel(ylabel, labelpad=8)
    ax.grid(axis="y", color=GRID, lw=1)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, pad=6)


def bars(ax, values, edges, color):
    n, _ = np.histogram(values, edges)
    w = np.diff(edges)
    ax.bar(edges[:-1] + w / 2, n, width=w * 0.88, color=color)
    return n


def table(data, name):
    with open(os.path.join(data, name)) as f:
        return list(csv.DictReader(f))


def twist(data, name):
    """Angle grid, probability per 10 degrees in percent, and the 99% range."""
    with open(os.path.join(data, name)) as f:
        r = json.load(f)
    deg, p = np.array(r["twist_deg"]), np.array(r["twist_probability"])
    c = np.cumsum(p)
    ends = [deg[np.searchsorted(c, q)] for q in (0.005, 0.995)]
    return deg, 100 * p * 10 / (deg[1] - deg[0]), ends


def main(data, out):
    best = np.array([float(r["best"]) for r in table(data, "crowd_mock_catalogs.csv")])
    lead = float(table(data, "crowd_real_catalog.csv")[0]["best"])
    cost = [float(r["cost_of_sharing_masses_and_spins"]) for r in table(data, "sharing_cost.csv")]
    real, twins = cost[0], np.array(cost[1:])
    deg, p, (low, high) = twist(data, "joint_real.json")
    _, fake, _ = twist(data, "joint_planted_1_90.json")

    fig, ax = plt.subplots(
        3, 1, figsize=(10, 14.2), gridspec_kw=dict(hspace=0.8, left=0.1, right=0.965, top=0.93, bottom=0.085)
    )

    share = 100 * np.mean(best >= lead)
    n = bars(ax[0], best, np.arange(4.6, 8.41, 0.2), BLUE)
    style(
        ax[0],
        "1. Crowd: luck alone makes a pair this good",
        f"Best look-alike pair in each of {len(best)} imaginary catalogs that contain no twins",
        "How alike the best pair looks (kinship score, log10)",
        "Catalogs",
    )
    ax[0].axvline(lead, color=ORANGE, lw=2.5)
    top = n.max() * 1.3
    ax[0].set_ylim(0, top)
    ax[0].text(lead + 0.06, top * 0.99, f"Our pair, {lead:.2f}", color=INK, fontweight="bold", va="top")
    ax[0].text(
        lead + 0.06,
        top * 0.885,
        f"{share:.0f}% of imaginary catalogs\nreach it or beat it",
        color=MUTED,
        va="top",
        linespacing=1.35,
    )

    n = bars(ax[1], twins, np.arange(0, 12.1, 0.5), BLUE)
    style(
        ax[1],
        "2. Tempo: the two recordings ask for different black holes",
        f"How much worse the fit gets if both must share masses and spins, against {len(twins)} planted twins",
        "Fit lost by sharing one set of masses and spins (ln likelihood)",
        "Planted twins",
    )
    ax[1].axvline(real, color=ORANGE, lw=2.5)
    top = n.max() * 1.12
    ax[1].set_xlim(0, 12)
    ax[1].set_ylim(0, top)
    ax[1].text(real + 0.18, top * 0.99, f"Our pair, {real:.1f}", fontweight="bold", va="top")
    ax[1].text(
        real + 0.18,
        top * 0.885,
        f"{np.sum(twins >= real)} of {len(twins)} planted twins\nlose as much",
        color=MUTED,
        va="top",
        linespacing=1.35,
    )

    for curve, color in ((fake, BLUE), (p, ORANGE)):
        ax[2].fill_between(deg, curve, color=color, alpha=0.16, lw=0)
        ax[2].plot(deg, curve, color=color, lw=2.5)
    style(
        ax[2],
        "3. Twist: this pair needs a turn that a galaxy cannot make",
        "A galaxy lens can turn the second copy by 0\u00b0 or 90\u00b0 of a wave cycle, nothing else",
        "Turn of the second wave against the first (degrees)",
        "Probability per 10\u00b0 (%)",
    )
    top = max(p.max(), fake.max()) * 1.22
    ax[2].set_xlim(-6, 360)
    ax[2].set_ylim(0, top)
    ax[2].set_xticks(range(0, 361, 45))
    for x in (0, 90):
        ax[2].plot([x, x], [0, top], color=INK, lw=1.5, ls=(0, (4, 3)))
    ax[2].text(5, top * 0.99, "Allowed: 0\u00b0", color=INK, va="top")
    ax[2].text(95, top * 0.99, "Allowed: 90\u00b0", color=INK, va="top")
    k = int(fake.argmax())
    ax[2].text(deg[k] + 24, fake[k] * 0.86, "Planted twin", fontweight="bold", va="top")
    ax[2].text(deg[k] + 24, fake[k] * 0.86 - top * 0.09, "turned by 90\u00b0", color=MUTED, va="top")
    k = int(p.argmax())
    ax[2].text(deg[k] + 18, p[k] * 1.02, "Our pair", fontweight="bold", va="top")
    ax[2].text(deg[k] + 18, p[k] * 1.02 - top * 0.09, f"needs {low:.0f}\u00b0 to {high:.0f}\u00b0", color=MUTED, va="top")
    fig.text(0.1, 0.018, "Data: LIGO, Virgo and KAGRA public releases (GWOSC, GWTC-6.0)", fontsize=11, color=MUTED)
    fig.savefig(out, dpi=200, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
