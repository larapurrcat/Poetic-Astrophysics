"""Figure: our spin measurements of the half-heard signals, from most backwards to most forwards.
Usage: python plot_faint.py FAINT.csv OUT.png      (FAINT.csv: judge.py table)"""
import csv, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TEXT, TEXT2, GRID, GRAY, BLUE = "#191919", "#666666", "#e6e6e6", "#8c8c8c", "#257de0"
rows = sorted(csv.DictReader(open(sys.argv[1])), key=lambda r: float(r["chi_eff"]))
suspects = [r["suspect"] == "True" for r in rows]
size = [10 + 50 * float(r["p_astro"]) for r in rows]

fig, ax = plt.subplots(figsize=(9.2, 4.6), dpi=200)
ax.axhline(0, color=GRAY, lw=1, zorder=1)
ax.axhspan(-1, -0.1, color="#f4f4f4", zorder=0)
ax.text(len(rows) + 0.2, -0.13, "clearly backwards", fontsize=8.5, color=TEXT2, ha="right", va="top")
for i, (r, s) in enumerate(zip(rows, suspects)):
    lo, mid, hi = (float(r[k]) for k in ("chi_eff_low", "chi_eff", "chi_eff_high"))
    ax.plot([i, i], [lo, hi], color=BLUE if s else GRAY, lw=1.3 if s else 0.9, alpha=0.9 if s else 0.45, zorder=3 if s else 2, solid_capstyle="round")
    ax.scatter([i], [mid], s=size[i], color=BLUE if s else GRAY, edgecolors="white", linewidths=1, zorder=5 if s else 4)
for i, (r, s) in enumerate(zip(rows, suspects)):
    if s:
        ax.text(i, float(r["chi_eff_low"]) - 0.03, r["name"][:8], fontsize=8, color=TEXT, fontweight="bold", rotation=90, ha="center", va="top", zorder=9)
ax.scatter([], [], s=46, color=BLUE, label="suspect: more than 10 to 1 for backwards, and probably clearly backwards")
ax.scatter([], [], s=46, color=GRAY, label="everything else")
ax.legend(loc="upper left", frameon=False, fontsize=9, labelcolor=TEXT, handletextpad=0.4)
ax.set_xlim(-1, len(rows) + 0.5); ax.set_ylim(-1.06, 1)
ax.set_xticks([])
ax.set_xlabel(f"{len(rows)} half-heard signals, from most backwards to most forwards. Bigger dots are more likely to be real mergers", color=TEXT, fontsize=10)
ax.set_ylabel("Effective spin (middle value and 90% range)", color=TEXT, fontsize=10)
for s in ("top", "right", "bottom"):
    ax.spines[s].set_visible(False)
ax.spines["left"].set_color(GRAY)
ax.tick_params(colors=TEXT2, labelsize=9)
ax.set_title("The half-heard signals", loc="left", fontsize=12, color=TEXT, fontweight="bold")
fig.tight_layout()
fig.savefig(sys.argv[2])
