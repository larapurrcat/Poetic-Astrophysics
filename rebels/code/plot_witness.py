"""Figure: does the second detector back up the first? How much more likely a merger becomes when we listen to Hanford and Livingston together
instead of to the better one alone.
Usage: python plot_witness.py SECOND_WITNESS.json OUT.png      (the table comes from faint/judge.py witness)"""
import json, sys
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["mathtext.default"] = "regular"
import matplotlib.pyplot as plt
import numpy as np

TEXT, TEXT2, GRID, GRAY, BLUE = "#191919", "#666666", "#e6e6e6", "#8c8c8c", "#257de0"
EDGE = 10                                                                # powers of ten that fit on the picture
GROUPS = [("rebel", "The seven"), ("known_merger", "Known faint mergers"), ("lookalike", "The signal that nearly fooled us"), ("noise", "Noise")]

table = json.load(open(sys.argv[1]))
rows = []
for kind, label in GROUPS:
    if kind in table:
        rows.append((label, None))
        rows += sorted(((name, r["gain in ln evidence"] / np.log(10)) for name, r in table[kind].items()), key=lambda r: -r[1])
fig, ax = plt.subplots(figsize=(8.4, 0.27 * len(rows) + 0.75), dpi=200)
ax.axvline(0, color=TEXT, lw=1, zorder=2)
for i, (name, power) in enumerate(rows):
    if power is None:
        ax.text(-0.225, -i, name, transform=ax.get_yaxis_transform(), fontsize=10, color=TEXT, fontweight="bold", va="center")
        continue
    color = BLUE if power > 0 else GRAY
    end = min(power, EDGE)                                               # the loudest run off the picture: an arrow and their number
    ax.plot([0, end], [-i, -i], color=color, lw=2, zorder=3, solid_capstyle="butt")
    ax.scatter([end], [-i], s=34, marker=">" if power > EDGE else "o", color=color, edgecolors="white", linewidths=1, zorder=4)
    ax.text(-0.2, -i, name, transform=ax.get_yaxis_transform(), fontsize=9, color=TEXT2, va="center")
    f = 10 ** power
    two = lambda x: f"{float(f'{x:.2g}'):,.0f}"                          # two digits are as good as it gets
    number = f"{f:.1g}" if f < 1 else f"{f / 1e6:.1f} million" if 1e6 <= f < 1e7 else two(f / 1e6) + " million" if 1e7 <= f < 1e9 else two(f) if f < 1e6 else rf"$10^{{{power:.0f}}}$"
    ax.text(end + (0.4 if power > 0 else -0.4), -i, number, fontsize=8.5, color=TEXT, va="center", ha="left" if power > 0 else "right")
ax.set_xlim(-6, EDGE + 2.8)
ax.set_ylim(-len(rows) + 0.4, 0.6)
ticks = list(range(0, EDGE + 1, 2))
ax.set_xticks(ticks, ["1" if t == 0 else rf"$10^{{{t}}}$" for t in ticks])
ax.set_yticks([])
ax.grid(axis="x", color=GRID, lw=0.8, zorder=0)
ax.set_axisbelow(True)
ax.set_xlabel("How many times more likely a merger is with both LIGO detectors than with the better one alone", fontsize=9.5, color=TEXT)
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.spines["bottom"].set_color(GRAY)
ax.tick_params(colors=TEXT2, labelsize=9)
fig.subplots_adjust(left=0.2, right=0.98, top=0.99, bottom=0.62 / (0.27 * len(rows) + 0.75))
fig.savefig(sys.argv[2])
