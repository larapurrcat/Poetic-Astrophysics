"""Time-frequency picture of GW250813 in each LIGO detector (public GWOSC strain).
Usage: python qscan.py STRAIN_DIR GPS OUT.png"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from gwpy.timeseries import TimeSeries

sdir, gps, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]
fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), dpi=200, sharey=True)
for ax, det in zip(axes, ["H1", "L1"]):
    ts = TimeSeries.read(f"{sdir}/{det}.hdf5", format="hdf5", path=f"{det}:GWOSC-4KHZ_R1_STRAIN")
    q = ts.q_transform(outseg=(gps - 0.6, gps + 0.15), qrange=(4, 64), frange=(16, 512), whiten=True)
    t = q.times.value - gps
    ax.pcolormesh(t, q.frequencies.value, q.value.T, vmin=0, vmax=25, cmap="viridis", shading="auto")
    ax.set_yscale("log"); ax.set_ylim(16, 512)
    ax.set_xlabel("Seconds around the merger", fontsize=9)
    ax.set_title(f"{det} (LIGO {'Hanford' if det == 'H1' else 'Livingston'})", fontsize=10, loc="left")
    ax.tick_params(labelsize=8)
axes[0].set_ylabel("Frequency (Hz)", fontsize=9)
fig.suptitle("GW250813: the chirp of a wrong-way merger (whitened Q-transform, public GWOSC data)",
             fontsize=10.5, x=0.01, ha="left", fontweight="bold")
fig.tight_layout()
fig.savefig(out)
