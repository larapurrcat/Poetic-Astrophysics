"""Tempo test: at the same mass ratio and spins, do the two signals have the same chirp mass?

The chirp mass sets how fast a signal sweeps upwards, its tempo. On its own it looks uncertain, because the
data allow many combinations of chirp mass, mass ratio and spin. For any one choice of mass ratio and spins
it is measured about four times better. Two copies of one wave must agree there too.

  python tempo.py official PE_1.h5 PE_2.h5
      uses the posterior samples LVK published, for every waveform model both events share
  python tempo.py catalog SAMPLES_DIR twins_ranked.csv OUT.csv
      the same for every pair that passed the first sieve (exploratory, not part of the vetting rules)
  python tempo.py planted PE_1.h5 STRAIN_1 PE_2.h5 STRAIN_2 OUT.csv [-n 120]
      how much worse do the fits to the recordings get when both must use one set of masses and spins?
      Measured for the real pair, then for one source planted twice in simulated noise, many times
"""

import argparse
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")  # one thread per worker process, set before numpy loads
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import copy
import csv
import multiprocessing as mp
from itertools import combinations_with_replacement

import h5py
import numpy as np
from scipy.optimize import minimize

# ---------------------------------------------------------------- official samples


def terms(shape, degree=3):
    """All products of the shape parameters up to third order."""
    out = [np.ones(len(shape))]
    for n in range(1, degree + 1):
        out += [np.prod(shape[:, list(c)], axis=1) for c in combinations_with_replacement(range(shape.shape[1]), n)]
    return np.column_stack(out)


class Samples:
    """Posterior samples of one event, with ln(chirp mass) fitted as a smooth function of the shape."""

    def __init__(self, mc, q, s1, s2, chi_p):
        self.mc, self.ln_mc = mc, np.log(mc)
        q = np.minimum(q, 1 / q)
        self.shape = np.column_stack([(q / (1 + q) ** 2 - 0.23) / 0.03, s1 / 0.3, q * s2 / 0.3, (chi_p - 0.4) / 0.3])
        x = terms(self.shape)
        self.fit = np.linalg.lstsq(x, self.ln_mc, rcond=None)[0]
        r = self.ln_mc - x @ self.fit
        self.width = 1.4826 * np.median(np.abs(r - np.median(r)))


def tempo_gap(a, b):
    """Difference in ln(chirp mass) at equal shape, averaged over the shapes both events allow, and its error."""
    rng = np.random.default_rng(0)
    size = 0.35 * np.vstack([a.shape, b.shape]).std(0)
    gaps = []
    for x, y in ((a, b), (b, a)):
        at = x.shape[rng.choice(len(x.shape), 1000, replace=False)]
        other = y.shape[rng.choice(len(y.shape), 1500, replace=False)]
        w = np.exp(-0.5 * (((at[:, None] - other[None]) / size) ** 2).sum(-1)).mean(1) + 1e-12
        gaps.append(np.sum(w * (terms(at) @ (a.fit - b.fit))) / w.sum())
    return np.mean(gaps), np.hypot(a.width, b.width)


def read_samples(path):
    out = {}
    with h5py.File(path) as f:
        for label in f:
            if "posterior_samples" in f[label]:
                p = f[label]["posterior_samples"][:]
                s1, s2 = p["a_1"] * np.cos(p["tilt_1"]), p["a_2"] * np.cos(p["tilt_2"])
                out[label] = Samples(p["chirp_mass"], p["mass_ratio"], s1, s2, p["chi_p"])
    return out


def official(a):
    first, second = read_samples(a.pe1), read_samples(a.pe2)
    for label in first:
        if label in second:
            x, y = first[label], second[label]
            gap, error = tempo_gap(x, y)
            print(
                f"{label:36s} chirp mass on its own {x.mc.mean():.3f}+-{x.mc.std():.3f} and {y.mc.mean():.3f}+-{y.mc.std():.3f};"
                f" at equal shape the first is {100 * gap:.2f}% +- {100 * error:.2f}% higher: {gap / error:.1f} times the error"
            )


def catalog(a):
    events, rows = {}, []
    with open(a.pairs) as f:
        pairs = [(r["event1"], r["event2"]) for r in csv.DictReader(f) if r["tier1"] in ("1", "True")]
    for e in sorted({e for p in pairs for e in p}):
        z = np.load(os.path.join(a.samples, e + ".npz"))
        s1, s2 = z["a_1"] * z["cos_tilt_1"], z["a_2"] * z["cos_tilt_2"]
        events[e] = Samples(z["chirp_mass"], z["mass_ratio"], s1, s2, z["chi_p"])
    for e1, e2 in pairs:
        gap, error = tempo_gap(events[e1], events[e2])
        rows.append((e1, e2, round(100 * gap, 3), round(100 * error, 3), round(gap / error, 2)))
    with open(a.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow("event1 event2 gap_percent error_percent gap_over_error".split())
        w.writerows(rows)
    z = np.abs([r[-1] for r in rows])
    print(
        f"{len(z)} pairs: {np.sum(z < 2)} within 2 times the error, {np.sum((z >= 2) & (z < 3))} at 2 to 3, {np.sum(z >= 3)} above 3"
    )


# ---------------------------------------------------------------- straight from the recordings

LOW, HIGH = np.array([9.0, 0.12, -0.95, -0.95]), np.array([9.8, 1.0, 0.95, 0.95])  # chirp mass, mass ratio, spins
STEP_SHAPE, STEP_PLACE = np.array([0.02, 0.12, 0.12, 0.12]), np.array([0.15, 0.1, 0.1])
SHAPES = np.array([(9.40, 0.70, 0.05, 0.05), (9.36, 0.45, 0.4, -0.5), (9.42, 0.60, -0.1, 0.35)])  # starting points


def lnl(fast, shape, place):
    """place = cosine of the tilt, right ascension, declination. Shapes outside the allowed box pay a penalty."""
    outside = np.sum(np.maximum(0, LOW - shape) / STEP_SHAPE + np.maximum(0, shape - HIGH) / STEP_SHAPE)
    return fast.lnl(np.r_[np.clip(shape, LOW, HIGH), np.clip(place[0], -1, 1), place[1:]]) - 10 * outside


def climb(f, x, step, evaluations):
    corners = np.vstack([x, x + np.diag(step)])
    o = dict(maxfev=evaluations, xatol=1e-4, fatol=5e-3, initial_simplex=corners)
    r = minimize(lambda v: -f(v), x, method="Nelder-Mead", options=o)
    return r.x, -r.fun


def find_place(fast, rng, hint=None):
    """Best sky position and tilt for one recording, from 300 random starts and the six most promising climbs."""
    shape = SHAPES[0]
    starts = [np.r_[rng.uniform(-1, 1), rng.uniform(0, 2 * np.pi), np.arcsin(rng.uniform(-1, 1))] for _ in range(300)]
    starts += [hint] if hint is not None else []
    starts.sort(key=lambda e: -lnl(fast, shape, e))
    return max((climb(lambda e: lnl(fast, shape, e), e, STEP_PLACE, 60) for e in starts[:6]), key=lambda r: r[1])[0]


def best_fit(recordings, shapes, places):
    """Highest total ln likelihood when all recordings share masses and spins but each keeps its own place."""
    best = None
    for shape in shapes:
        place, last = list(places), -np.inf
        for n in range(5):
            size = 1 if n < 2 else 0.4
            shape, _ = climb(lambda x: sum(lnl(f, x, p) for f, p in zip(recordings, place)), shape, size * STEP_SHAPE, 220)
            place = [climb(lambda x: lnl(f, shape, x), p, size * STEP_PLACE, 90)[0] for f, p in zip(recordings, place)]
            total = sum(lnl(f, shape, p) for f, p in zip(recordings, place))
            if total - last < 0.05:
                break
            last = total
        if best is None or total > best[0]:
            best = total, shape, place
    return best


def sharing_cost(first, second, rng, hint=None):
    """How much ln likelihood is lost when both recordings must use one set of masses and spins?"""
    pair = first, second
    alone = [best_fit([f], SHAPES[1:], [find_place(f, rng, hint)]) for f in pair]
    shared = best_fit(pair, [SHAPES[0], alone[0][1], alone[1][1]], [a[2][0] for a in alone])
    # start the separate fits once more from the shared solution, so that they can never come out worse
    again = [best_fit([f], [shared[1]], [p]) for f, p in zip(pair, shared[2])]
    alone = [max(a, b, key=lambda r: r[0]) for a, b in zip(alone, again)]
    return alone[0][0] + alone[1][0] - shared[0], alone, shared


def wanted_chirp_mass(fast, shape, place):
    """Chirp mass one recording asks for at a fixed mass ratio and spins: peak and width."""
    masses = np.arange(9.15, 9.75, 0.01)
    for _ in range(3):
        best = masses[np.argmax([lnl(fast, np.r_[m, shape], place) for m in masses])]
        place, _ = climb(lambda e: lnl(fast, np.r_[best, shape], e), place, STEP_PLACE, 120)
        masses = np.arange(best - 0.08, best + 0.08, 0.004)
    v = np.array([lnl(fast, np.r_[m, shape], place) for m in masses])
    w = np.exp(v - v.max())
    mean = np.sum(masses * w) / w.sum()
    return mean, np.sqrt(np.sum((masses - mean) ** 2 * w) / w.sum())


RECORDINGS = {}


def one_twin(seed):
    from joint import FastRecording, plant_twin

    twin = {k: copy.copy(r) for k, r in RECORDINGS.items()}
    for r in twin.values():
        r.data = dict(r.data)
    source = plant_twin(twin, seed, 90)
    place = np.r_[np.cos(source["theta_jn"]), source["ra"], source["dec"]]
    return sharing_cost(FastRecording(twin[1]), FastRecording(twin[2]), np.random.default_rng([11, seed]), place)[0]


def planted(a):
    from joint import FastRecording, Recording

    RECORDINGS.update({1: Recording(a.pe1, a.strain1), 2: Recording(a.pe2, a.strain2)})
    fast = [FastRecording(RECORDINGS[k]) for k in (1, 2)]
    real, alone, _ = sharing_cost(*fast, np.random.default_rng(0))
    for shape in ((0.7, 0.05, 0.05), (0.5, 0.1, 0.1), (0.9, 0.0, 0.1)):
        (m1, e1), (m2, e2) = (wanted_chirp_mass(f, shape, b[2][0]) for f, b in zip(fast, alone))
        gap, error = 200 * (m1 - m2) / (m1 + m2), 200 * np.hypot(e1, e2) / (m1 + m2)
        print(f"at mass ratio and spins {shape}: {m1:.3f} and {m2:.3f}, {gap:.2f}% +- {error:.2f}% apart")
    print(f"real pair: sharing masses and spins costs {real:.1f} in ln likelihood", flush=True)
    with mp.get_context("fork").Pool(a.procs) as pool:
        cost = np.array(pool.map(one_twin, range(a.n), chunksize=1))
    with open(a.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["pair", "cost_of_sharing_masses_and_spins"])
        w.writerows([("GW250906+GW250917", round(real, 3)), *((f"planted_{i}", round(c, 3)) for i, c in enumerate(cost))])
    print(
        f"{a.n} planted twins: average cost {cost.mean():.1f}, 95% below {np.quantile(cost, 0.95):.1f}, largest {cost.max():.1f}"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    s = p.add_subparsers(required=True)
    o = s.add_parser("official")
    o.add_argument("pe1"), o.add_argument("pe2"), o.set_defaults(run=official)
    o = s.add_parser("catalog")
    o.add_argument("samples"), o.add_argument("pairs"), o.add_argument("out"), o.set_defaults(run=catalog)
    o = s.add_parser("planted")
    for name in ("pe1", "strain1", "pe2", "strain2", "out"):
        o.add_argument(name)
    o.add_argument("-n", type=int, default=120), o.add_argument("--procs", type=int, default=4), o.set_defaults(run=planted)
    a = p.parse_args()
    a.run(a)
