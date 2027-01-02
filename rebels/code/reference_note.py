"""At which note do we describe the spins? A test with computed waves only. No recording is involved.

The orbit of a precessing pair wobbles, so its spins have to be described at some moment. LVK names the moment by the note the
pair sings then: 20 Hz. cogwheel takes the average note of the signal, 75 Hz for a pair like GW241225. This script asks LVK's
recipe (320, SpinTaylor) how far it can follow a pair, how many pairs it gives up on, and what that does to the wave.

Usage: python reference_note.py OUT.json [HOW_MANY=60]
"""
import contextlib, io, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import measure as M                                               # before numpy: it limits numpy to one core
import lal
import lalsimulation as ls
import numpy as np
from cogwheel import waveform

LIKE_GW241225 = 53.9                                              # chirp mass as seen from Earth (suns)
AVERAGE_NOTE = 75.0                                               # what cogwheel chose for GW241225 (Hz)


def pair(mc, rng):
    q, (a1, a2), way = rng.uniform(0.3, 1), rng.uniform(0, 0.95, 2), rng.normal(size=(2, 3))
    s1, s2 = (a * w / np.linalg.norm(w) for a, w in zip((a1, a2), way))
    m1 = mc * (1 + q) ** 0.2 / q ** 0.6
    return m1, m1 * q, s1, s2, float(np.arccos(rng.uniform(-1, 1)))


def chi_eff(m1, m2, s1, s2):
    return (m1 * s1[2] + m2 * s2[2]) / (m1 + m2)


def last_note(m1, m2, s1, s2):
    """The note at which the equations of the recipe end: the pair has all but merged."""
    speed = ls.SimInspiralSpinTaylorPNEvolveOrbit(1 / 4096, m1 * lal.MSUN_SI, m2 * lal.MSUN_SI, 20.0, 0.0, *s1, *s2, 0, 0, 1, 1, 0, 0,
                                                  0.0, 0.0, 1.0, 1.0, -1, 0, 7, 0, ls.SpinTaylorT4)[0].data.data
    return float((speed ** 3 / (np.pi * (m1 + m2) * lal.MTSUN_SI)).max())


def ours(f, m1, m2, s1, s2, view, note):
    """A wave as measure.py makes it, or None if the recipe gives up."""
    make = waveform.WaveformGenerator(("H",), 0.0, 0.0, "IMRPhenomXPHM", lalsimulation_commands=M.LVK)
    par = dict(m1=m1, m2=m2, s1x_n=s1[0], s1y_n=s1[1], s1z=s1[2], s2x_n=s2[0], s2y_n=s2[1], s2z=s2[2], iota=view, phi_ref=0.0,
               d_luminosity=1000.0, f_ref=note, l1=0.0, l2=0.0)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            return make.get_hplus_hcross(f, par)
    except RuntimeError:
        return None


def theirs(m1, m2, s1, s2, view):
    """The same wave the way LVK's program (bilby) makes it, with the settings of its analysis of GW241225."""
    d = lal.CreateDict()
    ls.SimInspiralWaveformParamsInsertPhenomXPrecVersion(d, 320)
    ls.SimInspiralWaveformParamsInsertPhenomXHMReleaseVersion(d, 122022)
    ls.SimInspiralWaveformParamsInsertPhenomXPFinalSpinMod(d, 2)
    p, c = ls.SimInspiralChooseFDWaveform(m1 * lal.MSUN_SI, m2 * lal.MSUN_SI, *s1, *s2, 1e9 * lal.PC_SI, view, 0.0, 0.0, 0.0, 0.0, 1 / 8, 13.33, 448.0,
                                          20.0, d, ls.GetApproximantFromString("IMRPhenomXPHM"))
    f = np.arange(p.data.length) / 8
    on = (f >= 20) & (f < 400) & (np.abs(p.data.data) > 0)
    return f[on], np.array([p.data.data[on], c.data.data[on]])


def match(f, a, b):
    noise = (30 / f) ** 6 + 1 + (f / 150) ** 2                    # roughly the shape of LIGO's noise
    dot = lambda x, y: np.sum(x.conj() * y / noise)
    return float(abs(dot(a, b)) / np.sqrt(dot(a, a).real * dot(b, b).real))


def main(out, n=60):
    rng, n = np.random.default_rng(2028), int(n)
    f = np.geomspace(20, 440, 200)
    pairs = [pair(LIKE_GW241225, rng) for _ in range(5 * n)]
    chi = np.array([chi_eff(*p[:4]) for p in pairs])
    ends = np.array([last_note(*p[:4]) for p in pairs[:n]])
    lost = {note: np.array([ours(f, *p, note) is None for p in pairs]) for note in (AVERAGE_NOTE, M.LOW_NOTE)}
    same = []
    for _ in range(n):                                            # any heavy pair
        p = pair(float(np.exp(rng.uniform(np.log(M.HEAVY), np.log(140)))), rng)
        g, wave = theirs(*p)
        mine = ours(g, *p, M.LOW_NOTE)
        same.append(0.0 if mine is None else match(g, wave, mine))
    res = {"pairs like GW241225 (chirp mass 53.9 suns)": 5 * n,
           "the recipe can follow them up to (Hz): 5, 50, 95%": np.percentile(ends, [5, 50, 95]).round(1).tolist(),
           "the same, chi_eff below -0.1": np.percentile(ends[chi[:n] < -0.1], [5, 50, 95]).round(1).tolist(),
           "share it gives up on": {f"spins described at {note:.0f} Hz": {"all": round(float(x.mean()), 3), "chi_eff above 0.1": round(float(x[chi > 0.1].mean()), 3),
                                    "chi_eff below -0.1": round(float(x[chi < -0.1].mean()), 3)} for note, x in lost.items()},
           "our wave against the one LVK's program makes, spins at 20 Hz, heavy pairs of any weight": {"pairs": n, "typical match": round(float(np.median(same)), 5), "worst match": round(min(same), 4)}}
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:])
