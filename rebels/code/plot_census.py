"""Figure: every merger's effective spin vs primary mass, with the confident wrong-way spinners labelled.
Usage: python plot_census.py census.csv summary.json OUT.png"""
import csv, json, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rows = [r for r in csv.DictReader(open(sys.argv[1])) if float(r["m2_source"]) > 3]
summ = json.load(open(sys.argv[2]))
rebels = set(summ["null_tests"]["bf_gt10_and_p_lt_m01_gt50"]["events"])
TEXT, TEXT2, GRID, GRAY, BLUE = "#191919", "#666666", "#e6e6e6", "#b5b5b5", "#257de0"

fig, ax = plt.subplots(figsize=(9, 5.2), dpi=200)
ax.axvspan(12, 20, color="#eef5fd", zorder=0, lw=0)
ax.text(15.5, -0.58, "12–20 M☉ window\n3 rebels found, noise\nalone would give 0.4",
        ha="center", va="center", fontsize=8.5, color=TEXT2)
ax.axhline(0, color=TEXT2, lw=0.8, zorder=1)
ax.text(5.05, 0.015, "spins aligned with the orbit ↑", fontsize=8, color=TEXT2, va="bottom")
ax.text(5.05, -0.015, "spins against the orbit ↓", fontsize=8, color=TEXT2, va="top")
for r in rows:
    m, y = float(r["m1_source"]), float(r["chi_eff_med"])
    lo, hi = float(r["chi_eff_lo90"]), float(r["chi_eff_hi90"])
    reb = r["event"] in rebels
    ax.plot([m, m], [lo, hi], color=BLUE if reb else GRAY, lw=1.6 if reb else 0.8,
            alpha=1 if reb else 0.55, zorder=3 if reb else 2, solid_capstyle="round")
    ax.scatter([m], [y], s=40 if reb else 12, color=BLUE if reb else GRAY, zorder=4 if reb else 2,
               edgecolors="white", linewidths=1.2 if reb else 0.5)
offs = {"GW241110_124123": (-8, -4), "GW250813_021200": (8, -14), "GW241225_082815": (8, -6),
        "GW230723_101834": (0, 12), "GW241127_061008": (8, 6), "GW250818_020858": (8, -14),
        "GW240920_073424": (8, 8)}
for r in rows:
    if r["event"] in rebels:
        dx, dy = offs.get(r["event"], (6, 6))
        ax.annotate(r["event"][:8], (float(r["m1_source"]), float(r["chi_eff_med"])), xytext=(dx, dy),
                    textcoords="offset points", fontsize=8.5, color=TEXT, fontweight="bold",
                    ha="left" if dx > 0 else ("right" if dx < 0 else "center"))
ax.set_xscale("log")
ax.set_xlim(5, 160); ax.set_ylim(-0.75, 0.75)
ax.set_xticks([5, 10, 20, 50, 100]); ax.set_xticklabels(["5", "10", "20", "50", "100"])
ax.set_xlabel("Mass of the heavier black hole (suns)", color=TEXT, fontsize=10)
ax.set_ylabel("Effective spin χ_eff (median and 90% range)", color=TEXT, fontsize=10)
ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
for s in ("top", "right"): ax.spines[s].set_visible(False)
for s in ("left", "bottom"): ax.spines[s].set_color(GRAY)
ax.tick_params(colors=TEXT2, labelsize=9)
ax.scatter([], [], s=40, color=BLUE, label="confident wrong-way spinner (7)")
ax.scatter([], [], s=12, color=GRAY, label=f"other black hole mergers ({len(rows) - len(rebels)})")
ax.legend(loc="upper right", frameon=False, fontsize=8.5, labelcolor=TEXT)
ax.set_title("Rebels: 297 black hole mergers (GWTC-1 to GWTC-6), public LVK data",
             loc="left", fontsize=11, color=TEXT, fontweight="bold")
fig.tight_layout()
fig.savefig(sys.argv[3])
