"""Figure: our spin measurements of the half-heard signals, from most backwards to most forwards, next to pieces of noise measured the same way.
Usage: python plot_faint.py FAINT.csv OUT.png [NOISE.csv]      (tables from judge.py table)"""
import csv, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TEXT, TEXT2, GRID, GRAY, BLUE = "#191919", "#666666", "#e6e6e6", "#8c8c8c", "#257de0"


def panel(ax, table, size, what):
    rows = sorted(csv.DictReader(open(table)), key=lambda r: float(r["chi_eff"]))
    ax.axhline(0, color=GRAY, lw=1, zorder=1)
    ax.axhspan(-1.1, -0.1, color="#f4f4f4", zorder=0)
    for i, r in enumerate(rows):
        s = r["suspect"] == "True"
        lo, mid, hi = (float(r[k]) for k in ("chi_eff_low", "chi_eff", "chi_eff_high"))
        ax.plot([i, i], [lo, hi], color=BLUE if s else GRAY, lw=1.4 if s else 0.9, alpha=0.9 if s else 0.45, zorder=3 if s else 2, solid_capstyle="round")
        ax.scatter([i], [mid], s=size(r), color=BLUE if s else GRAY, edgecolors="white", linewidths=1, zorder=5 if s else 4)
    ax.set_xlim(-1.5, len(rows) + 0.5); ax.set_ylim(-1.06, 1)
    ax.set_xticks([])
    ax.set_title(what.format(len(rows)), loc="left", fontsize=11, color=TEXT, fontweight="bold")
    n = sum(r["suspect"] == "True" for r in rows)
    ax.scatter([0.4], [0.9], s=30, color=BLUE, clip_on=False)
    ax.text(1.8, 0.9, f"{n or 'none'} {'passes' if n == 1 else 'pass'} the cut", fontsize=9.5, color=TEXT, va="center")
    for s in ("top", "right", "bottom"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color(GRAY)
    ax.tick_params(colors=TEXT2, labelsize=9)
    return len(rows)


tables = [sys.argv[1], *sys.argv[3:4]]
many = [sum(1 for _ in open(t)) - 1 for t in tables]
fig, axes = plt.subplots(1, len(tables), figsize=(9.2, 4.6), dpi=200, sharey=True, squeeze=False, width_ratios=many)
panel(axes[0][0], tables[0], lambda r: 10 + 50 * float(r["p_astro"]), "{} half-heard signals")
axes[0][0].set_xlabel("from most backwards to most forwards; bigger dots are more likely to be real", color=TEXT, fontsize=9.5)
axes[0][0].set_ylabel("Effective spin (middle value and 90% range)", color=TEXT, fontsize=10)
axes[0][0].text(many[0], -1.02, "shaded: clearly backwards", fontsize=8.5, color=TEXT2, ha="right", va="bottom")
if len(tables) > 1:
    panel(axes[0][1], tables[1], lambda r: 24, "{} pieces of noise")
    axes[0][1].set_xlabel("measured the same way", color=TEXT, fontsize=9.5)
    axes[0][1].tick_params(left=False)
    axes[0][1].spines["left"].set_visible(False)
fig.tight_layout()
fig.savefig(sys.argv[2])
