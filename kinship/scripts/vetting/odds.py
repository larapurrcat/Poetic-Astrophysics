"""How likely is a pair to be lensed, once we count how common such mergers are and how rare lenses are?

odds = rate of lensed pairs that look like this / (rate of mergers like the first x rate of mergers like the second)

  python odds.py catalog LIBRARY.npz POPULATION.h5 SAMPLES_DIR pairs_all.csv OUT.csv [--cut -1]
      every pair in the catalog with log10 overlap above the cut: masses, spins, sky, distances and time gap,
      but nothing from the waveform phase
  python odds.py provable LIBRARY.npz POPULATION.h5 SAMPLES_DIR OUT.csv
      for every merger: if a perfect twin of it had been heard 1 or 10 days later, equally loud, what odds would
      the published kind of measurements give the pair?
  python odds.py lead LIBRARY.npz POPULATION.h5 PE_1.h5 STRAIN_1 PE_2.h5 STRAIN_2 JOINT.npz JOINT.json OUT.json
      the lead pair with everything, using the joint analysis of the recordings (joint.py)
      with --planted SEED --twist DEG: the same for the planted twin of joint.py. What odds would a real twin get?
      (How common each of the two mergers is on its own then still comes from the samples of the real events.)
"""

import argparse
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")  # one thread per worker process, set before numpy loads
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import datetime as dt
import glob
import json
import multiprocessing as mp
import sys

import numba as nb
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

import overlap as kinship
from lenses import LUMINOSITY, Z, Library
from population import SHELL_GPC, Population, distance_prior_shape

KINSHIP_AREA = 399.0**2 / 2  # the kinship score assumes masses flat between 1 and 400
WORK = {}  # filled before worker processes start


# ---------------------------------------------------------------- the whole catalog

GAPS = np.geomspace(0.02, 4200, 26)
REDSHIFTS = np.concatenate([np.arange(0.05, 1.0, 0.075), np.arange(1.0, 5.01, 0.25)])
MU0, D_MU, N_MU = -2.0, 0.25, 44  # grid in ln(magnification)


def lens_table(lib):
    """Image pairs per merger, per day of gap and per unit ln(mu1), ln(mu2), for every gap and source redshift."""
    edge = MU0 - D_MU / 2
    i, j = (np.floor((np.log(m) - edge) / D_MU).astype(int) for m in (lib.mu1, lib.mu2))
    k = (i >= 0) & (i < N_MU) & (j >= 0) & (j < N_MU)
    cell = (i * N_MU + j)[k]
    table = np.empty((len(GAPS), len(REDSHIFTS), N_MU, N_MU), np.float32)
    for a, g in enumerate(GAPS):
        for b, z in enumerate(REDSHIFTS):
            h = np.bincount(cell, weights=lib.per_source_and_day(z, g)[k], minlength=N_MU**2)
            table[a, b] = gaussian_filter(h.reshape(N_MU, N_MU), 0.7, mode="constant") / D_MU**2
    return table


@nb.njit(fastmath=True)
def _overlap(x, y, running):
    s = 0.0
    for i in range(len(x)):
        for j in range(len(y)):
            q = 0.0
            for k in range(x.shape[1]):
                q += (x[i, k] - y[j, k]) ** 2
            if q < 60:
                s += np.exp(-0.5 * q)
            running[i * len(y) + j] = s
    return s


@nb.njit(fastmath=True)
def _lensed_rate(d1, d2, at, table, rate, ln_dl, dz, out):
    """Sum over source redshift of merger rate x lens table, where the magnifications follow from the distances."""
    a = max(0, min(int(at), len(table) - 2))
    w = at - a
    for s in range(len(d1)):
        r = 0.0
        for z in range(len(ln_dl)):
            u = (2 * (ln_dl[z] - np.log(d1[s])) - MU0) / D_MU
            v = (2 * (ln_dl[z] - np.log(d2[s])) - MU0) / D_MU
            if u < 0 or v < 0 or u >= N_MU - 1 or v >= N_MU - 1:
                continue
            i, j = int(u), int(v)
            p, q = u - i, v - j
            f = 0.0
            for c, share in ((a, 1 - w), (a + 1, w)):
                t = table[c, z]
                f += share * (
                    (1 - p) * ((1 - q) * t[i, j] + q * t[i, j + 1]) + p * ((1 - q) * t[i + 1, j] + q * t[i + 1, j + 1])
                )
            r += f * rate[s, z] * dz[z]
        out[s] = r * 4 / d1[s] / d2[s]


def day(event):
    return dt.datetime.strptime(event[2:], "%y%m%d_%H%M%S").timestamp() / 86400


class CatalogOdds:
    """Odds from published samples: parameters x (kinship order), kernel h, distances d and the rate of such mergers."""

    def __init__(self, library, population):
        self.table, self.pop = lens_table(Library(library)), Population(population)
        self.ln_dl, self.dz = np.log(np.interp(REDSHIFTS, Z, LUMINOSITY)), np.gradient(REDSHIFTS)
        self.source = np.interp(REDSHIFTS, Z, SHELL_GPC) / (1 + REDSHIFTS) ** 3 * self.pop.evolution(REDSHIFTS)

    def load(self, path):
        _, c, x = kinship.load(path, n=3000, seed=1)
        n = len(c["mass_1"])
        rows = np.random.default_rng(1).choice(n, 3000, replace=False) if n > 3000 else np.arange(n)
        d = c["luminosity_distance"][rows]
        m1, m2 = np.maximum(x[:, 0], x[:, 1]), np.minimum(x[:, 0], x[:, 1])
        alone = np.mean(self.pop.observed(m1, m2, d) * self.pop.spins(*x[:, 2:6].T) / distance_prior_shape(d)) * KINSHIP_AREA
        return x, kinship.bandwidth(x), d, alone

    def log10_odds(self, first, second, score, gaps, rng, n=700):
        """score = log10 overlap of the two posteriors, gaps in days. None where the posteriors never meet."""
        (x1, h1, d1, r1), (x2, h2, d2, r2) = first, second
        # draw parameters where the two measurements agree
        whiten = np.linalg.inv(np.linalg.cholesky(h1 + h2)).T
        i, j = (rng.choice(len(x), n, replace=len(x) < n) for x in (x1, x2))
        y = x2[j].copy()
        turn = y[:, kinship.RA] - np.median(x1[i][:, kinship.RA])
        y[:, kinship.RA] -= 2 * np.pi * np.round(turn / (2 * np.pi))
        running = np.empty(n * n)
        total = _overlap(x1[i] @ whiten, y @ whiten, running)
        if total <= 0:
            return None
        k = np.searchsorted(running, rng.random(300) * total)
        i, j = i[np.minimum(k // n, n - 1)], j[k % n]
        x = 0.5 * (x1[i] + x2[j])
        m1, m2 = np.maximum(x[:, 0], x[:, 1]), np.minimum(x[:, 0], x[:, 1])
        rate = np.array([self.pop.masses(m1 / (1 + z), m2 / (1 + z)) for z in REDSHIFTS]).T * self.source
        prior = distance_prior_shape(d1[i]) * distance_prior_shape(d2[j])
        odds = []
        for gap in gaps:
            out = np.empty(300)
            at = np.log(gap / GAPS[0]) / np.log(GAPS[1] / GAPS[0])
            _lensed_rate(d1[i], d2[j], at, self.table, rate, self.ln_dl, self.dz, out)
            lensed = np.mean(out * self.pop.spins(*x[:, 2:6].T) / prior) * KINSHIP_AREA * 365.25
            odds.append(score + np.log10(max(lensed, 1e-300) / (r1 * r2)))
        return odds


def catalog(a):
    model = CatalogOdds(a.library, a.population)
    pairs = pd.read_csv(a.pairs)
    pairs = pairs[pairs.log10_overlap > a.cut]
    names = sorted(set(pairs.event1) | set(pairs.event2))
    events = {e: model.load(os.path.join(a.samples, e + ".npz")) for e in names}
    no_rate = [e for e in events if not events[e][3] > 0]
    print(len(events), "events;", len(no_rate), "outside the black hole population model:", ", ".join(no_rate))
    rng, rows = np.random.default_rng(0), []
    for e1, e2, score in zip(pairs.event1, pairs.event2, pairs.log10_overlap):
        e1, e2 = sorted((e1, e2), key=day)
        gap, odds = day(e2) - day(e1), None
        if events[e1][3] > 0 and events[e2][3] > 0:
            odds = model.log10_odds(events[e1], events[e2], score, [gap], rng)
        rows.append((e1, e2, score, odds[0] if odds else np.nan, gap))
    r = pd.DataFrame(rows, columns=["event1", "event2", "log10_overlap", "log10_odds", "gap_days"])
    r = r.sort_values("log10_odds", ascending=False).round(5)
    r.to_csv(a.out, index=False)
    print(r.head(10).to_string(index=False))
    lead = np.where((r.event1 == "GW250906_122359") & (r.event2 == "GW250917_132154"))[0][0]
    print(f"{len(r)} pairs; the lead is number {lead + 1} with odds 1 to {10 ** -r.log10_odds.iloc[lead]:.3g}")
    print(f"sum of all odds, the expected number of lensed pairs in the catalog: {np.nansum(10**r.log10_odds):.2g}")


# ---------------------------------------------------------------- which twins could be proven?

LOW = np.array([1, 1, 0, 0, -1, -1, -np.inf, -1])  # physical limits, kinship order
HIGH = np.array([np.inf, np.inf, 0.99, 0.99, 1, 1, np.inf, 1])


def perfect_twin(job):
    """Median log10 odds over planted twins of one merger: the same measurement, shifted by the noise of both."""
    path, twins = job
    name = os.path.basename(path)[:-4]
    model, rng = WORK["model"], np.random.default_rng([9, *name.encode()])
    x, h, d, alone = event = model.load(path)
    if not alone > 0:
        return name, np.nan, np.nan
    odds = []
    for _ in range(twins):
        y = np.clip(x + x[rng.integers(len(x))] - x[rng.integers(len(x))], LOW, HIGH)
        y[:, kinship.RA] = np.mod(y[:, kinship.RA], 2 * np.pi)
        found = model.log10_odds(event, (y, h, d, alone), kinship.log10_overlap(x, h, y, h), (1.0, 10.0), rng)
        odds.append(found or [-30, -30])
    return name, *np.median(odds, axis=0)


def provable(a):
    WORK["model"] = CatalogOdds(a.library, a.population)
    jobs = [(p, a.n) for p in sorted(glob.glob(os.path.join(a.samples, "GW*.npz")))]
    with mp.get_context("fork").Pool(a.procs) as pool:
        r = pd.DataFrame(pool.map(perfect_twin, jobs, chunksize=2), columns=["event", "log10_odds_1_day", "log10_odds_10_days"])
    r = r.dropna().sort_values("log10_odds_1_day", ascending=False).round(3)
    r.to_csv(a.out, index=False)
    print(r.head(15).to_string(index=False))
    for c in r.columns[1:]:
        v = r[c]
        print(
            f"{c}: {(v > 0).sum()} of {len(v)} mergers above even odds, {(v > -2).sum()} above 1 to 100, median 1 to {10 ** -v.median():.0f}"
        )


# ---------------------------------------------------------------- the lead, with the recordings

LN_D = np.linspace(np.log(80), np.log(6000), 88)
DISTANCES, STEP_D = np.exp(LN_D), LN_D[1] - LN_D[0]


@nb.njit(fastmath=True)
def _by_distance(z, pattern, norm, cos_inc, cells, x, n_phase, step, project, rotate, out):
    """ln likelihood against distance, integrated over arrival time, for selected (polarisation, phase) cells."""
    total = np.empty(z.shape[1], np.complex128)
    for c in range(len(cells)):
        a = project(z, pattern, norm, cells[c] // n_phase, cos_inc, total)
        match = (total * rotate[cells[c] % n_phase]).real
        best = match.max()
        for g in range(len(x)):
            s = 0.0
            for t in range(len(match)):
                s += np.exp((match[t] - best) * x[g])
            out[c, g] = best * x[g] - 0.5 * a * x[g] * x[g] + np.log(s * step / 0.2)


def distance_likelihood(job):
    """For one shared source: likelihood of the two apparent distances, summed over polarisation and phase."""
    import joint

    x, turn = job
    cos_inc, ra, dec = x[4:]
    steps = turn * (joint.N_PHASE // 4)
    g1, g2 = joint.FAST[1].grid(x), joint.FAST[2].grid(x)
    s = g1 + np.roll(g2, -steps, axis=1)
    cells = np.where(s.ravel() > s.max() - 12)[0]
    k, m = cells // joint.N_PHASE, cells % joint.N_PHASE
    pick = {1: cells, 2: k * joint.N_PHASE + (m + steps) % joint.N_PHASE}
    curves = []
    for n in (1, 2):
        f = joint.FAST[n]
        series, norm = f.filter(*x[:4])
        z, pattern = joint._align(series, f.n_time, f.offset, f.response, f.location, f.gmst, ra, dec)
        o = np.empty((len(cells), len(DISTANCES)))
        _by_distance(
            z, pattern, norm, cos_inc, pick[n], 1000 / DISTANCES, joint.N_PHASE, joint.STEP, joint._project, joint.ROTATE, o
        )
        curves.append(np.exp(o - o.max()))
    both = curves[0].T @ curves[1]
    w = DISTANCES * STEP_D * WORK["distance_prior"]
    return (both / np.sum(both * w[:, None] * w[None, :])).astype(np.float32)


class PairDensity:
    """Image pairs per merger and per day of gap, per Mpc^2 of the two apparent distances."""

    def __init__(self, lib, gap, turn, missing=False):
        self.z = np.concatenate([np.arange(0.06, 1.0, 0.04), np.arange(1.0, 4.01, 0.15)])
        self.table = np.zeros((len(self.z), len(DISTANCES), len(DISTANCES)), np.float32)
        edges = np.append(LN_D - STEP_D / 2, LN_D[-1] + STEP_D / 2)
        for i, z in enumerate(self.z):
            w, d = lib.per_source_and_day(z, gap), np.interp(z, Z, LUMINOSITY)
            if missing:
                w = w * self.others_unseen(lib, d)
            k = (lib.turn == turn) & (w > 0)
            h, _, _ = np.histogram2d(
                np.log(d) - 0.5 * np.log(lib.mu1[k]), np.log(d) - 0.5 * np.log(lib.mu2[k]), bins=[edges, edges], weights=w[k]
            )
            h = gaussian_filter(h, 0.1 / STEP_D, mode="constant") / STEP_D**2
            self.table[i] = h / DISTANCES[:, None] / DISTANCES[None, :]

    @staticmethod
    def others_unseen(lib, d):
        """Chance that the remaining images of the same system escaped the catalog (a detector is on 80% of the time)."""
        p = np.ones(len(lib.mu1))
        for c in range(4):
            mu = np.abs(lib.images[lib.system, c, 0])
            other = np.isfinite(mu) & (lib.image1 != c) & (lib.image2 != c)
            far = d / np.sqrt(np.where(other, mu, 1))
            p *= np.where(other, 1 - 0.8 / (1 + (far / 1350.0) ** 6), 1)
        return p

    def rate(self, m1, m2, likelihood, pop):
        """Lensed pairs like this per year and per detector-frame mass^2, by source redshift."""
        z = self.z
        g = np.interp(z, Z, SHELL_GPC) / (1 + z) ** 3 * pop.evolution(z) * pop.masses(m1 / (1 + z), m2 / (1 + z))
        return g * np.einsum("zab,ab->z", self.table, likelihood * DISTANCES[:, None] * DISTANCES[None, :] * STEP_D**2)


def lead(a):
    import joint

    rng = np.random.default_rng(4)
    rec = {1: joint.Recording(a.pe1, a.strain1), 2: joint.Recording(a.pe2, a.strain2)}
    if a.planted is not None:
        joint.plant_twin(rec, a.planted, a.twist)
    joint.FAST.update({k: joint.FastRecording(r) for k, r in rec.items()})
    d, p = joint.distance_prior()
    WORK["distance_prior"] = np.interp(DISTANCES, d, p, right=0)
    result, files = json.load(open(a.joint_json)), np.load(a.joint_npz)
    lib, gap = Library(a.library), rec[2].tc - rec[1].tc
    gap /= 86400
    cases = {}
    for turn in (0, 1):  # the only twists a galaxy lens can make: none, or a quarter of a cycle
        x, w = files[f"x_{90 * turn}"], files[f"lnw_{90 * turn}"]
        w = np.exp(w - w.max())
        x = x[rng.choice(len(w), a.n, p=w / w.sum())]
        with mp.get_context("fork").Pool(a.procs) as pool:
            like = pool.map(distance_likelihood, [(v, turn) for v in x], chunksize=5)
        ln_c = (result["log10_c"][str(90 * turn)]) * np.log(10) - np.log(joint.KINSHIP_AREA / joint.MASS_AREA)
        cases[turn] = (x, like, ln_c, PairDensity(lib, gap, turn), PairDensity(lib, gap, turn, missing=True))
        print(f"twist {90 * turn}: ready", flush=True)

    def alone(k, pop):
        s = rec[k].samples
        size = pop.spins(s["a_1"], s["a_2"], np.cos(s["tilt_1"]), np.cos(s["tilt_2"]))
        dist = s["luminosity_distance"]
        return np.mean(pop.observed(s["mass_1"], s["mass_2"], dist) * size / np.interp(dist, d, p))

    def odds(pop, missing=False, ignore_waveform=False):
        spin, both, total, by_z = pop.aligned_spin(), alone(1, pop) * alone(2, pop), {}, 0
        for turn, (x, like, ln_c, density, density_missing) in cases.items():
            m1 = x[:, 0] * (1 + x[:, 1]) ** 0.2 * x[:, 1] ** -0.6
            use = density_missing if missing else density
            rate = np.array([use.rate(m, m * q, j, pop) for m, q, j in zip(m1, x[:, 1], like)])
            part = (
                np.exp(ln_c)
                / joint.MASS_AREA
                * 365.25
                / both
                * np.mean((spin(x[:, 2]) * spin(x[:, 3]))[:, None] * rate, axis=0)
            )
            total[turn] = np.trapezoid(part, use.z)
            by_z = by_z + part
        c = np.concatenate([[0], np.cumsum(0.5 * (by_z[1:] + by_z[:-1]) * np.diff(use.z))])
        return total, np.interp([0.05, 0.5, 0.95], c / c[-1], use.z)

    pop = Population(a.population)
    main, redshift = odds(pop)
    out = dict(
        odds=sum(main.values()),
        odds_by_twist={str(90 * k): v for k, v in main.items()},
        source_redshift_if_lensed_5_50_95=redshift.tolist(),
        other_images_must_be_missed=sum(odds(pop, missing=True)[0].values()),
        merger_rate_peaks_at_z2=sum(odds(Population(a.population, rate_peak=1.9))[0].values()),
        flat_spin_prior=sum(odds(Population(a.population, use_spins=False))[0].values()),
        population_draws=[
            sum(odds(Population(a.population, draw=int(i)))[0].values()) for i in rng.choice(pop.draws, 8, replace=False)
        ],
    )
    json.dump(out, open(a.out, "w"), indent=1, default=float)
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    s = p.add_subparsers(required=True)
    c = s.add_parser("catalog")
    for name in "library population samples pairs out".split():
        c.add_argument(name)
    c.add_argument("--cut", type=float, default=-1.0)
    c.set_defaults(run=catalog)
    c = s.add_parser("provable")
    for name in "library population samples out".split():
        c.add_argument(name)
    c.add_argument("-n", type=int, default=8), c.add_argument("--procs", type=int, default=4)
    c.set_defaults(run=provable)
    c = s.add_parser("lead")
    for name in "library population pe1 strain1 pe2 strain2 joint_npz joint_json out".split():
        c.add_argument(name)
    c.add_argument("-n", type=int, default=400), c.add_argument("--procs", type=int, default=4)
    c.add_argument("--planted", type=int), c.add_argument("--twist", type=float, default=90.0)
    c.set_defaults(run=lead)
    a = p.parse_args()
    a.run(a)
