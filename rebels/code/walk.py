"""Walkers that draw a map of one range of chirp masses, for bells.py --only.

A net that throws at random can miss a narrow place that fits well, and it stays calm while it does: nothing in its catch tells it so. Walkers work the other
way round. Each one stands on a binary and takes steps from there. It always takes a step that fits better, and one that fits worse now and then, just often
enough that in the end the time spent in each place is the chance of that place. How far and which way to step it learns from two others (differential evolution,
ter Braak 2006): it adds the way from one to the other to its own place. Most steps change only one to four properties, the others change all of them. Angles go around in circles.

Walkers know which places matter most, not how much all of them together weigh. So they draw the map, and bells.py does the weighing.
They can also get stuck. That is why several groups start from different places, and `join` shows whether they end up saying the same.

Usage: python walk.py START.npz OUT.npz LOW HIGH RAW_DIR EVENT GPS CHIRP_MASS OUT_DIR --net STEPS [measure.py's other options]
       python walk.py join OUT.npz GROUP.npz GROUP.npz [GROUP.npz ...]
START.npz: binaries in LVK's names, from lvk_samples.py or from our own runs (corner.py map). LOW and HIGH: chirp masses in suns, as heard on Earth. OUT.npz: one third of the
steps is thrown away, the rest is the map, again in LVK's names. join puts the groups together and prints the largest gap between them for every property.
"""
import sys
import measure as M                                       # before numpy: it limits numpy to one core
import numpy as np
import rounds
from bells import stretch
from scipy.special import ndtr

WALKERS, KINDS, STEP, SPREAD = 48, (0.1, 0.3, 0.6), 2.38, 0.4      # walkers in a group; how often they jump the whole way, change everything, change a few properties; usual length of a step, and how much it varies
NAMES = "theta_jn mass_ratio a_1 a_2 tilt_1 tilt_2 phi_jl phi_12 chirp_mass chi_eff chi_p lnl".split()


def walk(net, start, low, high, steps, say):
    net.f_ref, rng = 20.0, net.rng                                     # LVK describes the spins at the moment the pair sings 20 Hz
    net.span = max(net.span[0], low), min(net.span[1], high)
    lo, hi = np.log(net.span)
    d = dict(np.load(start))
    there = np.flatnonzero((np.log(d["chirp_mass"]) > lo) & (np.log(d["chirp_mass"]) < hi))
    z = stretch(net, {k: v[there] for k, v in d.items() if len(v) == len(d["chirp_mass"])})
    p = d["counts"][there] if "counts" in d else np.ones(len(there))
    at = np.c_[ndtr(z[:, :8]), z[:, 8]][rng.choice(len(z), WALKERS, replace=len(z) < WALKERS, p=p / p.sum())]
    at[:, 6] = (at[:, 6] + 0.5 * (at[:, 5] < 0.5)) % 1                 # the angle itself, so that nothing jumps when we pass the edge of the orbit

    def binary(y):
        u = y[None, :8].copy()
        u[0, 6] = (u[0, 6] - 0.5 * (u[0, 5] < 0.5)) % 1
        return {**net.uncube(u), "lnm": y[8:9].copy()}

    def fit(y):
        if not lo < y[8] < hi:
            return -np.inf
        try:
            return net.like.lnlike_and_metadata(net.binary(binary(y), 0, np.exp(y[8])))[0]
        except RuntimeError:
            return -np.inf

    lnl = np.array([fit(y) for y in at])
    lost = ~np.isfinite(lnl)
    at[lost], lnl[lost] = at[np.argmax(lnl)], lnl.max()
    trail, fits, moved = [], [], 0
    for t in range(steps):
        for i in range(WALKERS):
            a, b = rng.choice(np.delete(np.arange(WALKERS), i), 2, replace=False)
            way = np.r_[net.apart(at[a, :8], at[b, :8]), at[a, 8] - at[b, 8]]
            kind = rng.choice(3, p=KINDS)
            which = np.arange(9) if kind < 2 else rng.choice(9, rng.integers(1, 5), replace=False)
            new = at[i].copy()
            new[which] += way[which] * (1.0 if kind == 0 else STEP / np.sqrt(2 * len(which)) * np.exp(SPREAD * rng.normal()))
            new[:8] = net.fold(new[None, :8])[0]
            f = fit(new)
            if np.log(rng.random()) < f + 2 * new[8] - lnl[i] - 2 * at[i, 8]:      # LVK's assumptions fill the cube evenly, and the chirp mass counts squared
                at[i], lnl[i], moved = new, f, moved + 1
        trail.append(at.copy())
        fits.append(lnl.copy())
        if t % 20 == 19:
            say(f"step {t + 1}: moved {moved / WALKERS / 20:.2f} of the time, fits {np.quantile(lnl, [.1, .5, .9]).round(1)}")
            moved = 0
    y, f = np.concatenate(trail[steps // 3:]), np.concatenate(fits[steps // 3:])
    y, first, counts = np.unique(y, axis=0, return_index=True, return_counts=True)
    x = {k: np.concatenate([binary(one)[k] for one in y]) for k in binary(y[0])}
    q, view = np.exp(x["lnq"]), x["view"]
    wobble = np.maximum(x["a1"] * np.sqrt(1 - x["c1"] ** 2), q * (4 * q + 3) / (4 + 3 * q) * x["a2"] * np.sqrt(1 - x["c2"] ** 2))
    return dict(zip(NAMES, (np.arccos(view), q, x["a1"], x["a2"], np.arccos(x["c1"]), np.arccos(x["c2"]), (x["phase"] + np.pi * (view < 0)) % rounds.ANGLES, x["between"], np.exp(y[:, 8]), x["chi"], wobble, f[first]))), counts / WALKERS / len(trail[steps // 3:])


def gap(x, w, y, v):
    """The largest difference between two crowds: how many lie below a value, whichever value shows it best."""
    all_, i, j = np.sort(np.r_[x, y]), np.argsort(x), np.argsort(y)
    below = lambda s, c: np.r_[0, np.cumsum(c)][np.searchsorted(s, all_, "right")]
    return np.abs(below(x[i], w[i] / w.sum()) - below(y[j], v[j] / v.sum())).max()


def join(out, *groups):
    d = [dict(np.load(g)) for g in groups]
    print(f"largest gap between two groups. Chance alone makes gaps of up to {1.36 * np.sqrt(2 / WALKERS):.2f} if every walker counts once")
    for k in NAMES:
        # an angle has no first value: try twelve places to cut the circle, and take the largest gap
        turns = np.arange(12) * rounds.ANGLES / 12 if k.startswith("phi") else [0.0]
        f = (lambda x, t: (x + t) % rounds.ANGLES) if k.startswith("phi") else (lambda x, t: x)
        print(f"{k:12s}", *(f"{max(gap(f(d[i][k], t), d[i]['counts'], f(d[j][k], t), d[j]['counts']) for t in turns):.2f}" for i in range(len(d)) for j in range(i)))
    np.savez(out, **{k: np.concatenate([x[k] for x in d]) for k in d[0]})


if __name__ == "__main__":
    if sys.argv[1] == "join":
        join(*sys.argv[2:])
        sys.exit()
    start, out, low, high = sys.argv[1:5]
    del sys.argv[1:5]

    def run(net, steps, most=None, say=print):
        found, counts = walk(net, start, float(low), float(high), int(steps), say)
        np.savez(out, **found, counts=counts)
        say(f"{len(counts)} places")
        sys.exit()
    rounds.Net.run = run
    M.main()
