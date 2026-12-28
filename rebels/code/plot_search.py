"""Figure: what our own search heard in four days, next to what noise alone can do, and how loud our seven are for the same search.
Usage: python plot_search.py OUT_DIR OUT.png [SEVEN.json [COMPARISON.json]]
OUT_DIR: what search/scan.py and search/scan.py list wrote. SEVEN.json: the same search on the recordings of the seven (results/search/the_seven.json).
COMPARISON.json (search/compare.py) adds the names of LVK's mergers in those days, if there are any."""
import json, os, pathlib, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "search"))
from scan import SHIFTS, loudest, noise_alone                      # before numpy: it limits numpy to one core
import matplotlib
matplotlib.rcdefaults()                                            # gwpy brings its own style
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

TEXT, TEXT2, GRID, GRAY, BLUE, ORANGE = "#191919", "#666666", "#e6e6e6", "#8c8c8c", "#257de0", "#d95926"
FIND, MAYBE = 0.01, 0.25                                           # false alarms per day (SEARCH_RULES.md)
(noise, seconds), (_, with_finds, _) = noise_alone(sys.argv[1]), loudest(sys.argv[1])
ours = json.load(open(pathlib.Path(sys.argv[1], "candidates.json")))
days, lived = seconds / 86400, seconds / 86400 * len(SHIFTS)
seven = json.load(open(sys.argv[3])) if len(sys.argv) > 3 else []
names = {}
if len(sys.argv) > 4:
    for r in json.load(open(sys.argv[4]))["LVK's mergers and likely signals"]:
        near = [x for x in ours if abs(x["gps"] - r["gps"]) < 0.5]
        if near:
            names[near[0]["gps"]] = r["name"][:8] + ("" if r["published merger"] else " (half-heard)")

fig, ax = plt.subplots(figsize=(9.2, 4.8), dpi=200)
x, most = noise[::-1, 0], 1 / lived * days
if len(with_finds) > len(noise):
    y = with_finds[::-1, 0]
    ax.step(y, (np.arange(len(y)) + 1) * most, where="post", color=GRID, lw=2, label="the same with our finds left in: a loud merger also meets shifted noise")
ax.step(np.r_[x[0], x], np.r_[most * 0.45, (np.arange(len(x)) + 1) * most], where="post", color=GRAY, lw=2, label=f"what noise alone makes, from {lived:.0f} days with one detector shifted in time")
heard = [r for r in ours if r["clean"] >= 7.5]
ax.scatter([r["clean"] for r in heard], np.arange(len(heard)) + 1, s=30, color=BLUE, edgecolors="white", linewidths=0.8, zorder=4, label=f"what we heard in the {days:.1f} days of the lottery")
for limit, words in ((FIND, "a find: luck makes one in 100 days"), (MAYBE, "a maybe: luck makes one in four days")):
    ax.axhline(limit * days, color=GRID, lw=1.2, zorder=0)
    ax.text(0.995, limit * days * 1.06, words, transform=ax.get_yaxis_transform(), fontsize=8.5, color=TEXT2, ha="right", va="bottom")
for i, r in enumerate(heard):
    if r["gps"] in names:
        ax.annotate(names[r["gps"]], (r["clean"], i + 1), xytext=(7, 0), textcoords="offset points", fontsize=9, color=TEXT, va="center")
if seven:
    at = [max(r["false_alarms_per_day"] * days, most * 0.45) if not r["quieter_than_this"] else most * 0.45 for r in seven]
    ax.scatter([r["clean_loudness"] for r in seven], at, s=64, marker="D", color=ORANGE, edgecolors="white", linewidths=1.2, zorder=5, label="our seven, each in its own 68 minutes")
    beside = []
    for r, y in sorted(zip(seven, at), key=lambda z: z[0]["clean_loudness"]):
        right = y > most or any(abs(np.log(r["clean_loudness"] / b)) < 0.05 for b in beside)      # the name goes to the right, or above
        beside.append(r["clean_loudness"])
        ax.annotate(r["name"][:8], (r["clean_loudness"], y), xytext=(9, 0) if right else (0, 9), textcoords="offset points", fontsize=9, color=TEXT, va="center" if right else "bottom", ha="left" if right else "center")
ax.set_xscale("log"), ax.set_yscale("log")
widest = max([r["clean"] for r in heard] + [x[0]] + [r["clean_loudness"] for r in seven])
ax.set_xlim(7.5, widest * 1.12)
ax.set_ylim(most * 0.3, 60)
ticks = [v for v in (8, 9, 10, 12, 15, 20, 30) if v < widest * 1.12]
ax.set_xticks(ticks, [str(v) for v in ticks]), ax.set_xticks([], minor=True)
ax.set_yticks([0.01, 0.1, 1, 10], ["0.01", "0.1", "1", "10"]), ax.set_yticks([], minor=True)
ax.set_xlabel("Clean loudness of the pair (both detectors together, bangs marked down)", color=TEXT, fontsize=10)
ax.set_ylabel(f"How many at least this loud in {days:.1f} days", color=TEXT, fontsize=10)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax.spines[s].set_color(GRAY)
ax.tick_params(colors=TEXT2, labelsize=9)
for h in ax.legend(loc="upper right", frameon=False, fontsize=9, labelcolor=TEXT).legend_handles:
    if isinstance(h, plt.Line2D):
        h.set_linewidth(2)
fig.tight_layout()
fig.savefig(sys.argv[2])
