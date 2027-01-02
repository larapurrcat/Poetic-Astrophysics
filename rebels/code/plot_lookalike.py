"""Figure: GW240408, the half-heard signal that nearly fooled us, next to a real merger that is just as heavy and just as faint.
Usage: python plot_lookalike.py OUT.png RAW_DIR=EVENT=GPS=RUN_DIR RAW_DIR=EVENT=GPS=RUN_DIR      (the real merger first)
With OUT.json in place of OUT.png it saves the curves, which skydex/images/witness.html draws for the Skydex entry.
RUN_DIR is the folder measure.py wrote. Each panel is one detector: the recording with every note divided by its usual loudness, cut
to the notes a heavy pair makes (20 to 300 Hz), and on top what the best-fitting merger would have done there."""
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "faint"))
import glitch as F
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import butter, sosfiltfilt

TEXT, TEXT2, GRID, GRAY, BLUE = "#191919", "#666666", "#e6e6e6", "#8c8c8c", "#257de0"
NAMES = {"H1": "Hanford", "L1": "Livingston"}
NOTES = butter(4, [20, 300], "bandpass", fs=F.G.FS, output="sos")

curves = []
fig, axes = plt.subplots(2, 2, figsize=(9.2, 5.2), dpi=200, sharex=True, sharey=True)
for row, (job, what) in enumerate(zip(sys.argv[2:4], ("A real merger", "Nearly fooled us"))):
    raw, event, gps, run = job.split("=")
    p, folder = F.fit(run, float(gps)), os.path.join(raw, event)
    F.G.best_sample, F.G.template = (lambda *_: p), F.template
    F.G.load = lambda path, det: F.recording(os.path.join(folder, f"{det[0]}_{event}.hdf5"), det, float(gps))
    for ax, det in zip(axes[row], NAMES):
        _, _, s, a = F.G.analyse("", event, folder, det)
        near, quiet = np.abs(a["t"]) < 0.5, (np.abs(a["t"]) > 0.5) & (np.abs(a["t"]) < 7)
        data, model = (sosfiltfilt(NOTES, a[k].astype(float)) for k in ("data", "model"))
        data, model = data[near] / data[quiet].std(), model[near] / data[quiet].std()
        t = a["t"][near]
        curves.append({"event": event, "detector": NAMES[det], "loudness": round(float(s["snr"]), 1), "seconds": np.round(t[::4], 5).tolist(),
                       "recorded": np.round(data[::4], 2).tolist(), "merger": np.round(model[::4], 2).tolist()})
        ax.axhline(0, color=GRID, lw=1, zorder=0)
        ax.plot(a["t"][near], data, color=GRAY, lw=0.9, label="what the detector recorded")
        ax.plot(a["t"][near], model, color=BLUE, lw=1.6, label="what the best-fitting merger would do")
        ax.text(0.015, 0.95, f"{what}, {NAMES[det]}", transform=ax.transAxes, fontsize=10, color=TEXT, fontweight="bold", va="top")
        ax.text(0.015, 0.85, f"{event[:8]}, loudness {s['snr']:.1f}", transform=ax.transAxes, fontsize=9, color=TEXT2, va="top")
        print(event, det, "loudness %.1f, chi2 %.2f, leftover %.1f (p %.2f)" % (s["snr"], s["chisq"], s["leftover loudness"], s["leftover p"]), flush=True)
for ax in axes.flat:
    ax.set_xlim(-0.3, 0.15)
    ax.set_xticks([-0.3, -0.2, -0.1, 0, 0.1])
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(GRAY)
    ax.tick_params(colors=TEXT2, labelsize=9)
for ax in axes[1]:
    ax.set_xlabel("Seconds from the merger", color=TEXT, fontsize=10)
for ax in axes[:, 0]:
    ax.set_ylabel("Swing (1 = usual noise)", color=TEXT, fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper left", ncols=2, frameon=False, fontsize=9.5, labelcolor=TEXT, bbox_to_anchor=(0.05, 1))
if sys.argv[1].endswith(".json"):
    json.dump(curves, open(sys.argv[1], "w"))
else:
    fig.savefig(sys.argv[1])
