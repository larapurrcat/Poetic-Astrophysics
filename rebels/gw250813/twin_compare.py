"""How a wrong-way spin changes the song: GW250813's masses with spins flipped.
Generates the same binary (detector-frame masses, face-on, 20 Hz start) with aligned spins
chi_z = -0.2 (wrong-way, as measured) and +0.2 (the 'obedient twin'), using IMRPhenomXAS.
Usage: python twin_compare.py OUT.png OUT.json"""
import json, sys
import numpy as np
import lal, lalsimulation as ls
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

z = 0.135  # redshift of GW250813 (posterior median, NRSur7dq4 run)
m1, m2 = 34.1 * (1 + z), 28.9 * (1 + z)
fs, flow = 4096.0, 20.0
res, waves = {}, {}
for name, chi in [("wrong-way (chi = -0.2)", -0.2), ("obedient twin (chi = +0.2)", 0.2)]:
    hp, hc = ls.SimInspiralChooseTDWaveform(m1 * lal.MSUN_SI, m2 * lal.MSUN_SI, 0, 0, chi, 0, 0, chi,
                                            1e6 * lal.PC_SI * 2000, 0.0, 0.0, 0.0, 0.0, 0.0,
                                            1 / fs, flow, flow, None, ls.IMRPhenomXAS)
    h = hp.data.data
    t = np.arange(len(h)) / fs + float(hp.epoch)
    amp = np.abs(h + 1j * hc.data.data)
    tpk = t[np.argmax(amp)]
    phase = np.unwrap(np.angle(hp.data.data - 1j * hc.data.data))
    pre = t <= tpk
    cycles = (phase[pre][-1] - phase[pre][0]) / (2 * np.pi)
    res[name] = dict(duration_from_20Hz_s=float(tpk - t[0]), cycles_from_20Hz=float(abs(cycles)),
                     peak_strain=float(amp.max()))
    waves[name] = (t - tpk, h)
fig, ax = plt.subplots(figsize=(9, 3.4), dpi=200)
for (name, (t, h)), c in zip(waves.items(), ["#257de0", "#b5b5b5"]):
    ax.plot(t, h / np.abs(h).max(), color=c, lw=1.2 if c == "#257de0" else 0.9, label=name,
            zorder=3 if c == "#257de0" else 2)
ax.set_xlim(-0.35, 0.03)
ax.set_xlabel("Seconds before the merger", fontsize=9)
ax.set_yticks([])
for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
ax.legend(frameon=False, fontsize=8.5, loc="upper left")
ax.set_title("Same two black holes, spins flipped: the wrong-way pair sings fewer cycles before it merges",
             loc="left", fontsize=10, fontweight="bold")
fig.tight_layout(); fig.savefig(sys.argv[1])
json.dump(res, open(sys.argv[2], "w"), indent=1)
print(json.dumps(res, indent=1))
