"""Weigh an answer of measure.py with the assumptions a set of fakes was drawn from.

measure.py starts from LVK's assumptions, in which big spins and nearby mergers are rare. Our fakes are drawn differently:
every chi_eff, mass ratio and loudness in a range equally likely. A fair score for a ruler has to use the same assumptions
as the fakes, otherwise fakes with big spins come out too small even if the ruler is perfect.

The sum below starts from cogwheel's universe that stands still, so it uses those weights (weights_flat, see distances.py).
"""
import numpy as np

FARTHEST = 15_000                                        # Mpc, as far as cogwheel looks


def random_chi(q_min, n=2_000_000):
    """How often each chi_eff comes up for random spins and even mass ratios, the pool the fakes were picked from."""
    rng = np.random.default_rng(0)
    q, a1, a2 = rng.uniform(q_min, 1, n), rng.uniform(0, 0.99, n), rng.uniform(0, 0.99, n)
    c1, c2 = rng.uniform(-1, 1, (2, n))
    h, e = np.histogram((a1 * c1 + q * a2 * c2) / (1 + q), bins=np.linspace(-1, 1, 201), density=True)
    return (e[1:] + e[:-1]) / 2, h


def all_distances(d, loudness):
    """A sample knows how its fit changes when the pair moves closer or further away. So go over all distances, once with the fakes' assumption about
    loudness and once with cogwheel's (even in volume), and return the ratio. Judging each sample only by the distance it was drawn with gives the same
    answer on average, but with much more noise."""
    now, r = np.sqrt(d["h_h"]), np.linspace(0.02, 50, 2500)
    best, reach, out = d["lnl"] / now + now / 2, now * d["d_luminosity"], np.empty(len(now))      # the loudness at which each wave fits best; loudness times distance
    for i in range(0, len(now), 1000):
        b, c = best[i:i + 1000, None], reach[i:i + 1000, None]
        fit = np.exp(-0.5 * (r - b) ** 2)
        out[i:i + 1000] = (fit * loudness(r)).sum(1) / (fit * r ** -4.0 * (r > c / FARTHEST)).sum(1) / c[:, 0] ** 3
    return out


def fair_weights(d, chi, mchirp, loudness, q_min=0.3, pool=None, each_ln=False):
    """D: the arrays of a samples.npz. CHI, MCHIRP: ranges. LOUDNESS: a range, or a function (how likely is this loudness?).
    EACH_LN: chirp masses drawn evenly in ln instead of evenly."""
    q, mc, x = d["q"], d["mchirp"], d["chi_eff"]
    pool = pool or random_chi(q_min)
    inside = (q > q_min) * (x > chi[0]) * (x < chi[1]) * (mc > mchirp[0]) * (mc < mchirp[1])     # where the fakes come from. Nothing else counts
    w = d["weights_flat" if "weights_flat" in d else "weights"] / (mc * q ** -1.2 * (1 + q) ** 0.4) / np.where(inside, np.interp(x, *pool), 1)
    w = w * all_distances(d, loudness if callable(loudness) else lambda rho: (rho > loudness[0]) & (rho < loudness[1]))
    if each_ln:
        w = w / mc
    w = w * inside
    return w / w.sum()


def spread(x, w):
    o = np.argsort(x)
    return np.interp([0.05, 0.5, 0.95], np.cumsum(w[o]), x[o])
