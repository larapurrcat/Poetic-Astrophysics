"""Which way does each black hole in GW250813 point? Tilt of each spin from the orbit's axis,
all five LVK analyses pooled (equal weight). 0 deg = spinning with the orbit, 180 = against it.
Usage: python spin_compass.py ALLWF.npz OUT.png"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = np.load(sys.argv[1])
labs = sorted({k.split("|")[0] for k in d.files if k.endswith("|cos_tilt_1")})
rng = np.random.default_rng(1)
pool = {i: np.concatenate([rng.choice(d[f"{l}|cos_tilt_{i}"], 8000) for l in labs]) for i in (1, 2)}
fig, axes = plt.subplots(1, 2, figsize=(9, 4.2), dpi=200, subplot_kw=dict(projection="polar"))
bins = np.linspace(0, np.pi, 19)
for ax, i, name in zip(axes, (1, 2), ("heavier black hole (34 suns)", "lighter black hole (29 suns)")):
    th = np.arccos(np.clip(pool[i], -1, 1))
    h, _ = np.histogram(th, bins=bins, density=True)
    prior = np.sin(0.5 * (bins[1:] + bins[:-1])) / 2           # random directions
    ratio = h / prior / (h / prior).max()
    width = bins[1] - bins[0]
    for b, r in zip(bins[:-1], ratio):
        col = "#257de0" if b + width / 2 > np.pi / 2 else "#b5b5b5"
        ax.bar(b + width / 2, r, width=width * 0.92, color=col, edgecolor="white", linewidth=1)
    ax.set_thetamin(0); ax.set_thetamax(180); ax.set_theta_zero_location("N"); ax.set_theta_direction(-1)
    ax.set_yticks([]); ax.set_xticks(np.radians([0, 45, 90, 135, 180]))
    ax.set_xticklabels(["with orbit\n0°", "45°", "90°", "135°", "against\n180°"], fontsize=8)
    p = np.mean(pool[i] < 0)
    ax.set_title(f"{name}\n{p:.0%} chance it points against the orbit (random: 50%)", fontsize=9, pad=12)
fig.suptitle("GW250813's spin compass: how strongly the data favour each tilt, compared with random directions",
             fontsize=10, fontweight="bold", x=0.01, ha="left")
fig.tight_layout()
fig.savefig(sys.argv[2])
