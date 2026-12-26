"""How a wrong-way spin changes the song: the same two black holes as GW250813, spins flipped.

Same detector-frame masses, face-on, spins along the orbit of chi = -0.2 (wrong-way, about what was measured),
0 (no spin) and +0.2 (the 'obedient twin'). Cycles are counted from the moment the wave passes 20 Hz to its peak,
with two independent waveform models (IMRPhenomXAS and SEOBNRv4).

Usage: python twin_compare.py OUT.png OUT.json"""
import json, sys
import numpy as np
import lal, lalsimulation as ls
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

Z = 0.135                                       # redshift of GW250813 (posterior median, NRSur7dq4 run)
M1, M2, FS = 34.1 * (1 + Z), 28.9 * (1 + Z), 8192.0
NAMES = {-0.2: "wrong-way (chi = -0.2)", 0.0: "no spin (chi = 0)", 0.2: "obedient twin (chi = +0.2)"}


def wave(chi, model):
    # start the generator at 10 Hz so that the 20 Hz crossing itself is inside the waveform
    hp, hc = ls.SimInspiralChooseTDWaveform(M1 * lal.MSUN_SI, M2 * lal.MSUN_SI, 0, 0, chi, 0, 0, chi,
                                            1e6 * lal.PC_SI * 660, 0, 0, 0, 0, 0, 1 / FS, 10.0, 20.0, None, model)
    h = hp.data.data - 1j * hc.data.data
    amp, phase = np.abs(h), np.unwrap(np.angle(h))
    freq = np.abs(np.gradient(phase) * FS / 2 / np.pi)
    peak = int(np.argmax(amp))
    early = np.flatnonzero((np.arange(len(h)) < peak) & (amp > amp.max() * 1e-3) & (freq < 20))
    i20 = early[-1]
    ring = freq[peak + int(0.004 * FS):peak + int(0.010 * FS)].mean()
    return {"seconds_from_20Hz": round((peak - i20) / FS, 3),
            "cycles_from_20Hz": round(abs(phase[peak] - phase[i20]) / 2 / np.pi, 1),
            "pitch_at_peak_Hz": round(float(freq[peak])), "ringing_Hz": round(float(ring))}, \
        (np.arange(len(h)) - peak) / FS, hp.data.data


res, curves = {}, {}
for chi, name in NAMES.items():
    res[name] = {}
    for label, model in (("IMRPhenomXAS", ls.IMRPhenomXAS), ("SEOBNRv4", ls.SEOBNRv4)):
        res[name][label], t, h = wave(chi, model)
        if label == "IMRPhenomXAS":
            curves[chi] = (t, h)
json.dump(res, open(sys.argv[2], "w"), indent=1)
print(json.dumps(res, indent=1))

fig, ax = plt.subplots(figsize=(9, 3.4), dpi=200)
for chi, color, lw in ((0.2, "#b5b5b5", 0.9), (-0.2, "#257de0", 1.2)):
    t, h = curves[chi]
    ax.plot(t, h / np.abs(h).max(), color=color, lw=lw, label=NAMES[chi])
ax.set_xlim(-0.35, 0.03)
ax.set_xlabel("Seconds before the merger", fontsize=9)
ax.set_yticks([])
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.legend(frameon=False, fontsize=8.5, loc="upper left")
ax.set_title("Same two black holes, spins flipped: the wrong-way pair sings fewer cycles before it merges",
             loc="left", fontsize=10, fontweight="bold")
fig.tight_layout()
fig.savefig(sys.argv[1])
