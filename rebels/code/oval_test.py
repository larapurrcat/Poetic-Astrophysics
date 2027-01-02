"""The oval orbit test: could an ordinary pair on an oval orbit look like a pair that spins backwards?

Both shorten the signal, so one can pass for the other. We compute waves for oval orbits (SEOBNRv5EHM, spins along the
orbit), with an eccentricity between 0 and 0.3 when the main note passes 20 Hz, every value equally likely, hang them on
the wall of wave_wall.py, and ask GW241110 again. The rule was fixed beforehand (RULES.md).

The oval waves need pyseobnr (pip install pyseobnr) and take about half a second each, so there are two steps:
  python oval_test.py waves RAW_DIR REF.json WAVES.npz HOW_MANY SEED      REF.json: mchirp, q, s1z, s2z of the best fit
  python oval_test.py fit   RAW_DIR REF.json OUT.json WAVES.npz [WAVES2.npz ...]
Doubling the mass of a pair only makes its wave twice as slow and twice as strong, so one computed wave serves for a
whole range of masses.
"""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(k, "1")
import json, sys, warnings
warnings.filterwarnings("ignore")
import numpy as np
from scipy.optimize import brentq
import lal
from wave_wall import F, MERGER_AT, RATE, SECONDS, Recording, Wall, component_masses, pairs_like, wave

EVENT, GPS, LOWEST, LOUDNESS = "GW241110_124123", 1415277701.6666, {"H": 20, "L": 30}, 10.5
FROM, QUOTED, MOST = 14.0, 20.0, 0.3             # the waves start at 14 Hz; the eccentricity is quoted at 20 Hz
GRID = np.arange(-int(11.5 * RATE), int(0.1 * RATE)) / RATE
STEPS, WIDTH = 17, 0.014                         # values of the chirp mass per pair, and how far to either side (fraction)


def size_of_orbit(e):
    """Peters (1964): how the orbit shrinks as it becomes round."""
    return e ** (12 / 19) / (1 - e ** 2) * (1 + 121 / 304 * e ** 2) ** (870 / 2299)


def eccentricity_at(e, f, new):
    """Eccentricity when the main note reaches NEW Hz, if it is E at F Hz."""
    if e < 1e-6:
        return 0.0
    goal = size_of_orbit(e) * (f / new) ** (2 / 3)
    return brentq(lambda x: size_of_orbit(x) - goal, 1e-9, 0.95)


def oval(mass, q, s1z, s2z, e, anomaly):
    """Loudness and phase of the main note of an oval pair against time (s), merger at zero."""
    from pyseobnr.generate_waveform import generate_modes_opt
    unit = mass * lal.MTSUN_SI
    t, h = generate_modes_opt(1 / q, s1z, s2z, np.pi * FROM * unit, eccentricity=e, rel_anomaly=anomaly, approximant="SEOBNRv5EHM",
                              settings=dict(return_modes=[(2, 2)], EccIC=1, M=mass, dt=1 / 4096))
    h, t = h["2,2"], t * unit
    a, p = np.abs(h), -np.unwrap(np.angle(h))
    a *= np.sin(np.pi / 2 * ((t - t[0]) / 0.5).clip(0, 1)) ** 2                     # fades in over half a second
    return np.interp(GRID, t, a, left=0, right=0).astype(np.float32), np.interp(GRID, t, p).astype(np.float64)


def notes(a, p, mass, stretch):
    """The same wave for a pair STRETCH times as heavy, as notes F, scaled like wave_wall.wave (100 Mpc)."""
    n = SECONDS * RATE
    t = (np.arange(n) / RATE - MERGER_AT) / stretch
    x = np.interp(t, GRID, a, left=0, right=0) * np.exp(1j * np.interp(t, GRID, p))
    h = np.fft.fft(x)[:len(F)] / RATE * np.exp(2j * np.pi * F * MERGER_AT)
    return h * mass * stretch * lal.MRSUN_SI / (1e8 * lal.PC_SI)


def match(h, h0, weight):
    """How alike two waves sound to the detectors (0 to 1), at the best arrival time and phase."""
    n = SECONDS * RATE
    z = np.abs(np.fft.ifft(h * h0.conj() * weight, n)).max() * n
    return z / np.sqrt(np.sum(abs(h) ** 2 * weight) * np.sum(abs(h0) ** 2 * weight))


def reference(rec, ref):
    on, h0 = F >= 19, np.zeros(len(F), complex)
    h0[on] = wave(F[on], ref["mchirp"], ref["q"], ref["s1z"], ref["s2z"])
    return h0, sum(rec.filter[d] ** 2 for d in rec.dets)


def make_waves(raw, ref, out, n, seed):
    ref, rng = json.load(open(ref)), np.random.default_rng(int(seed))
    rec = Recording(raw, EVENT, "HL", LOWEST)
    h0, weight = reference(rec, ref)
    # a sanity check: the two recipes agree on the reference itself
    m1, m2 = component_masses(ref["mchirp"], ref["q"])
    a, p = oval(m1 + m2, ref["q"], ref["s1z"], ref["s2z"], 0.0, 0.0)
    print("round orbit, both recipes, how alike: %.4f" % max(match(notes(a, p, m1 + m2, 1 + x), h0, weight) for x in np.arange(-0.01, 0.0101, 0.001)), flush=True)
    # the round pair that sounds most like the reference, for many mass ratios and spins (no limit on how badly it fits)
    m, q, s1, s2 = pairs_like(rec, ref, LOUDNESS, rng, n=int(n), keep=60.0, width=0.0, steps=1)
    ecc, turn = rng.uniform(0, MOST, len(q)), rng.uniform(0, 2 * np.pi, len(q))
    keep = []
    for i in range(len(q)):
        m1, m2 = component_masses(m[i], q[i])
        mass, e = 0.97 * (m1 + m2), eccentricity_at(ecc[i], QUOTED, FROM)
        try:
            a, p = oval(mass, q[i], s1[i], s2[i], e, turn[i])
        except Exception as problem:
            print("no wave for", q[i], s1[i], s2[i], ecc[i], str(problem)[:80], flush=True)
            continue
        x = np.arange(-0.12, 0.0651, 0.0025)
        fits = [match(notes(a, p, mass, 1 + y), h0, weight) for y in x]
        k = int(np.argmax(fits))
        loss = LOUDNESS ** 2 / 2 * (1 - fits[k] ** 2)
        if loss < 20:
            keep.append((q[i], s1[i], s2[i], ecc[i], turn[i], mass, 1 + x[k], loss, a, p))
        if i % 100 == 0:
            print(i, len(q), len(keep), "loss %.1f" % loss, "edge" if k in (0, len(x) - 1) else "", flush=True)
    names = ("q", "s1z", "s2z", "e20", "anomaly", "mass", "stretch", "loss", "a", "p")
    np.savez(out, **{k: np.array([row[j] for row in keep]) for j, k in enumerate(names)})
    print("kept", len(keep), "of", len(q), flush=True)


def fit(raw, ref, out, *files):
    ref = json.load(open(ref))
    rec = Recording(raw, EVENT, "HL", LOWEST)
    d = [np.load(f) for f in files]
    d = {k: np.concatenate([x[k] for x in d]) for k in d[0].files}
    n, steps = len(d["q"]), np.linspace(-WIDTH, WIDTH, STEPS)
    again = lambda x: np.repeat(x, STEPS)
    stretch = (d["stretch"][:, None] * (1 + steps)).ravel()
    q, mass = again(d["q"]), again(d["mass"]) * stretch
    on = F >= 19
    make = lambda i: notes(d["a"][i // STEPS], d["p"][i // STEPS], d["mass"][i // STEPS], stretch[i])[on]
    wall = Wall(rec, mass * q ** 0.6 / (1 + q) ** 1.2, q, again(d["s1z"]), again(d["s2z"]), make=make, training=3000, tolerance=1e-4)
    lnl, e = wall.fit(rec.cut(GPS)), again(d["e20"])
    print(len(q), "waves,", wall.rank, "building blocks, at most %.2g of a wave lost (%.2g for those that fit)" % (wall.missing, wall.lost[lnl > lnl.max() - 8].max()), flush=True)
    w = wall.prior * wall.size.sum(0) ** 1.5 * np.exp(lnl - lnl.max())
    back, round_ = wall.chi < 0, e < 0.03
    res = {"pairs": n, "every orbit from 0 to 0.3": wall.answer(lnl)}
    for lo, hi in ((0, 0.05), (0, 0.1), (0.1, 0.2), (0.2, 0.3)):
        s = (e >= lo) & (e < hi)
        v = w[s] / w[s].sum()
        res[f"eccentricity {lo} to {hi}"] = {"weight": float(w[s].sum() / w.sum()), "backwards at all": float(v[back[s]].sum()), "clearly backwards": float(v[wall.chi[s] < -0.1].sum()),
                                             "best fit": float(lnl[s].max()), "best backwards": float(lnl[s & back].max()), "best ordinary": float(lnl[s & ~back].max())}
    o = np.argsort(e)
    res["eccentricity at 20 Hz, 50% and 90% below"] = [float(x) for x in np.interp([0.5, 0.9], np.cumsum(w[o]) / w.sum(), e[o])]
    k = int(np.where(back, -np.inf, lnl).argmax())
    res["best ordinary oval wave"] = {"ln likelihood": float(lnl[k]), "eccentricity": float(e[k]), "chi_eff": float(wall.chi[k]), "q": float(q[k]), "mchirp": float(wall.mchirp[k])}
    res["best backwards, nearly round"] = float(lnl[back & round_].max()) if (back & round_).any() else None
    json.dump(res, open(out, "w"), indent=1)
    np.savez(out.replace(".json", "_waves.npz"), lnl=lnl, w=w / w.sum(), chi=wall.chi, q=q, e20=e, mchirp=wall.mchirp)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    {"waves": make_waves, "fit": fit}[sys.argv[1]](*sys.argv[2:])
