"""Figure: what our own search heard, next to what noise alone can do.
Usage: python plot_search.py OUT_DIR OUT.png [COMPARISON.json]
OUT_DIR: what search/scan.py and search/scan.py list wrote. COMPARISON.json (search/compare.py) adds the names of LVK's mergers."""
import json, os, pathlib, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "search"))
from scan import SHIFTS, loudest, noise_alone                      # before numpy: it limits numpy to one core
import matplotlib
matplotlib.rcdefaults()                                            # gwpy brings its own style
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

TEXT, TEXT2, GRID, GRAY, BLUE = "#191919", "#666666", "#e6e6e6", "#8c8c8c", "#257de0"
FIND, MAYBE = 0.01, 0.25                                           # false alarms per day (SEARCH_RULES.md)
(noise, seconds), (_, with_finds, _) = noise_alone(sys.argv[1]), loudest(sys.argv[1])
ours = json.load(open(pathlib.Path(sys.argv[1], "candidates.json")))
days, lived = seconds / 86400, seconds / 86400 * len(SHIFTS)
names = {}
if len(sys.argv) > 3:
    for r in json.load(open(sys.argv[3]))["LVK's mergers and likely signals"]:
        near = [x for x in ours if abs(x["gps"] - r["gps"]) < 0.5]
        if near:
            names[near[0]["gps"]] = r["name"][:8] + ("" if r["published merger"] else " (half-heard)")

fig, ax = plt.subplots(figsize=(9.2, 4.8), dpi=200)
x = noise[::-1, 0]
if len(with_finds) > len(noise):
    y = with_finds[::-1, 0]
    ax.step(y, (np.arange(len(y)) + 1) / lived * days, where="post", color=GRID, lw=2, label="the same with our finds left in: a loud merger also meets shifted noise")
ax.step(x, (np.arange(len(x)) + 1) / lived * days, where="post", color=GRAY, lw=2, label=f"what noise alone makes, from {lived:.0f} days with one detector shifted in time")
heard = [r for r in ours if r["clean"] >= 8]
ax.scatter([r["clean"] for r in heard], np.arange(len(heard)) + 1, s=46, color=BLUE, edgecolors="white", linewidths=1.2, zorder=4, label=f"what we heard in {days:.1f} days")
for limit, words in ((FIND, "a find: luck makes one in 100 days"), (MAYBE, "a maybe: luck makes one in four days")):
    ax.axhline(limit * days, color=GRID, lw=1.2, zorder=0)
    ax.text(0.995, limit * days, words, transform=ax.get_yaxis_transform(), fontsize=8.5, color=TEXT2, ha="right", va="bottom")
for i, r in enumerate(heard):
    if r["gps"] in names:
        ax.annotate(names[r["gps"]], (r["clean"], i + 1), xytext=(7, 0), textcoords="offset points", fontsize=9, color=TEXT, va="center")
ax.set_yscale("log")
ax.set_xlim(8, max([r["clean"] for r in heard] + [x[0]]) + 1.2)
ax.set_xlabel("Clean loudness of the pair (both detectors together, bangs marked down)", color=TEXT, fontsize=10)
ax.set_ylabel(f"How many at least this loud in {days:.1f} days", color=TEXT, fontsize=10)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax.spines[s].set_color(GRAY)
ax.tick_params(colors=TEXT2, labelsize=9)
ax.legend(loc="upper right", frameon=False, fontsize=9, labelcolor=TEXT)
fig.tight_layout()
fig.savefig(sys.argv[2])
