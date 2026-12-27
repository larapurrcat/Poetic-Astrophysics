"""The set of waves we search with: enough that every pair in our range sounds almost like one of them.

Range: chirp mass 7 to 30 suns as seen on Earth, mass ratio 0.25 to 1, both holes spinning along or against the orbit with
the same chi from -0.9 to +0.6. We throw random pairs and keep one only if no kept wave sounds at least ALIKE like it, until
almost every new pair is already covered (a "stochastic bank"). "Alike" is the overlap of two whitened waves at the best
arrival time and phase, 1 for the same wave. We stop when 98 of 100 new pairs are already covered.

Usage: python bank.py ASD.npz BANK.npz [ALIKE]          ASD.npz: f, asd (the typical noise curve the bank is built for)
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from wave_wall import component_masses, wave                       # before numpy: it limits numpy to one core
import numpy as np

LIGHT, HEAVY, Q_MIN, CHI = 7.0, 30.0, 0.25, (-0.9, 0.6)
F = np.arange(20, 480, 0.25)                                       # coarse notes are enough to compare waves


def notes(mc, q, chi, asd):
    h = wave(F, mc, q, chi, chi) / asd
    return (h / np.linalg.norm(h)).astype(np.complex64)


def overlap(h, others):
    """Best over arrival time and phase, against many waves at once."""
    n = 2 ** 11                                                    # 4 s of sliding in steps of 2 ms
    return np.abs(np.fft.ifft(h * others.conj(), n, axis=1)).max(1) * n


def rhythm(h, weight, bands=40):
    """The phase of a wave without arrival time and starting phase, in a few numbers. Waves that sound alike lie close together
    in them, so they tell us which kept waves to compare with first. They never decide anything by themselves."""
    p = np.unwrap(np.angle(h))
    x = F - weight @ F
    p = p - weight @ p
    p = p - x * (weight @ (x * p)) / (weight @ (x * x))
    return np.add.reduceat(p * weight, EDGES[:-1]) / np.sqrt(np.add.reduceat(weight, EDGES[:-1]))


EDGES = np.unique(np.searchsorted(F, np.geomspace(20, 300, 41)))


def build(asd, alike=0.95, seed=1, new=0.02, lately=5000):
    """Stop when less than NEW of the last LATELY tries were pairs that no kept wave covers."""
    rng = np.random.default_rng(seed)
    weight = F ** (-7 / 3) / asd ** 2
    weight /= weight.sum()
    kept, waves, songs, tried, when = [], np.empty((20000, len(F)), np.complex64), np.empty((20000, len(EDGES) - 1)), 0, []
    while tried < lately or sum(t > tried - lately for t in when[-lately:]) > new * lately:
        tried += 1
        # light pairs need far more waves: draw evenly in mchirp^(-5/3)
        x = rng.uniform(HEAVY ** (-5 / 3), LIGHT ** (-5 / 3))
        mc, q, chi = x ** -0.6, rng.uniform(Q_MIN, 1), rng.uniform(*CHI)
        h = notes(mc, q, chi, asd)
        song, n = rhythm(h, weight), len(kept)
        order = np.argsort(np.sum((songs[:n] - song) ** 2, 1))
        if any(overlap(h, waves[order[a:b]]).max() > alike for a, b in ((0, 6), (6, 40), (40, 300)) if a < n):
            continue
        waves[n], songs[n] = h, song
        kept.append((mc, q, chi)); when.append(tried)
        if len(kept) % 500 == 0:
            print(len(kept), "waves after", tried, "tries", flush=True)
    return np.array(kept), tried


if __name__ == "__main__":
    d = np.load(sys.argv[1])
    kept, tried = build(np.interp(F, d["f"], d["asd"]), float(sys.argv[3]) if len(sys.argv) > 3 else 0.95)
    np.savez(sys.argv[2], mchirp=kept[:, 0], q=kept[:, 1], chi=kept[:, 2])
    print(len(kept), "waves kept,", tried, "tried")
