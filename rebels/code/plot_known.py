"""Figure: our own spin measurements next to LVK's, for the mergers that LVK has published.
Usage: python plot_known.py KNOWN.json OWN_DIR WAVEFORM_CHECK.csv OUT.png      (KNOWN.json: judge.py known; OWN_DIR: results/own)"""
import csv, glob, json, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TEXT, TEXT2, GRID, GRAY, BLUE = "#191919", "#666666", "#e6e6e6", "#8c8c8c", "#257de0"
known = json.load(open(sys.argv[1]))
same = {r["event"]: [float(r[k]) for k in ("lo90", "chi_eff_med", "hi90")] for r in csv.DictReader(open(sys.argv[3])) if r["analysis"].split(":")[1] == "IMRPhenomXPHM-SpinTaylor"}
seven = {f.split("/")[-1][:-5]: json.load(open(f))["chi_eff 5, 50, 95%"] for f in sorted(glob.glob(sys.argv[2] + "/*.json"))}

fig, ax = plt.subplots(figsize=(6.6, 6.4), dpi=200)
ax.plot([-0.65, 0.72], [-0.65, 0.72], color=TEXT2, lw=0.8, ls=(0, (4, 3)), zorder=1)
ax.text(0.60, 0.635, "same answer", fontsize=8.5, color=TEXT2, rotation=45, rotation_mode="anchor", ha="right", va="bottom")
ax.axhline(0, color=GRID, lw=1, zorder=0)
ax.axvline(0, color=GRID, lw=1, zorder=0)


def cross(lvk, ours, color, size, z):
    ax.plot([lvk[0], lvk[2]], [ours[1]] * 2, color=color, lw=0.9, alpha=0.45, zorder=z, solid_capstyle="round")
    ax.plot([lvk[1]] * 2, [ours[0], ours[2]], color=color, lw=0.9, alpha=0.45, zorder=z, solid_capstyle="round")
    ax.scatter([lvk[1]], [ours[1]], s=size, color=color, edgecolors="white", linewidths=1, zorder=z + 2)


for r in known["each"]:
    cross(r["LVK"], r["ours"], GRAY, 34, 2)
for e, ours in seven.items():
    cross(same[e], ours, BLUE, 46, 5)
for e, (dx, dy, side) in {"GW241110_124123": (-7, 6, "right"), "GW241225_082815": (-8, 6, "right")}.items():
    ax.annotate(e[:8], (same[e][1], seven[e][1]), xytext=(dx, dy), textcoords="offset points", fontsize=9, color=TEXT, fontweight="bold", ha=side, zorder=9, bbox=dict(fc="white", ec="none", pad=1, alpha=0.85))
ax.scatter([], [], s=46, color=BLUE, label="the seven that lean backwards")
ax.scatter([], [], s=34, color=GRAY, label=f"{known['mergers']} faint mergers with a published spin")
ax.legend(loc="upper left", frameon=False, fontsize=9, labelcolor=TEXT, handletextpad=0.4)
ax.set_xlim(-0.65, 0.72); ax.set_ylim(-0.65, 0.72); ax.set_aspect("equal")
ax.set_xlabel("LVK's effective spin (middle value and 90% range)", color=TEXT, fontsize=10)
ax.set_ylabel("Ours, from the same recordings", color=TEXT, fontsize=10)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax.spines[s].set_color(GRAY)
ax.tick_params(colors=TEXT2, labelsize=9)
ax.set_title("Two programs, the same black holes", loc="left", fontsize=12, color=TEXT, fontweight="bold")
fig.tight_layout()
fig.savefig(sys.argv[4])
