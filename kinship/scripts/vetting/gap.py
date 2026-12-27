"""Check 4: does an 11-day gap with the louder copy second look like a galaxy lens?

M = p(gap, loudness ratio | galaxy lens) / p(gap, loudness ratio | two unrelated mergers).

usage: python gap.py LIBRARY.npz POPULATION.h5 SAMPLES_DIR catalog_files.csv OUT.json
"""

import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

from lenses import LUMINOSITY, Z, Library
from population import SHELL_GPC, Population

FIRST, SECOND, GAP = "GW250906_122359", "GW250917_132154", 11.04


def detectable(d):
    """Rough chance that a merger with chirp mass near 9.4 at this apparent distance is in the catalog."""
    return 1 / (1 + (d / 1350.0) ** 6)


def merger_rate(z, population):
    """Mergers per unit redshift whose detector-frame chirp mass is 8.5 to 10.5."""
    rng = np.random.default_rng(0)
    m1, m2 = rng.uniform(3, 20, (2, 20000))
    chirp = (m1 * m2) ** 0.6 / (m1 + m2) ** 0.2 * (1 + z)
    k = (m2 < m1) & (chirp > 8.5) & (chirp < 10.5)
    return np.mean(population.masses(m1, m2) * k) * 289 * population.evolution(z) / (1 + z) * np.interp(z, Z, SHELL_GPC)


def main(library, population, samples, catalog, out):
    lib = Library(library)
    thin = lib.thin(20)
    ln_ratio = np.log(lib.mu2 / lib.mu1)  # above zero: the second copy is the louder one
    bins = np.linspace(-6, 6, 61)
    mid = 0.5 * (bins[1:] + bins[:-1])
    gaps = np.geomspace(0.01, 3000, 60)
    z_grid = np.concatenate([np.arange(0.06, 1.0, 0.06), np.arange(1.0, 5.01, 0.25)])
    at_gap, any_gap, curve = [], [], []  # detectable image pairs per merger at each source redshift
    for z in z_grid:
        d = np.interp(z, Z, LUMINOSITY)
        seen = detectable(d / np.sqrt(lib.mu1)) * detectable(d / np.sqrt(lib.mu2))
        at_gap.append(np.histogram(ln_ratio, bins, weights=seen * lib.per_source_and_day(z, GAP))[0])
        any_gap.append(lib.per_source(z) * np.histogram(ln_ratio, bins, weights=seen)[0])
        curve.append([np.sum(seen[::20] * thin.per_source_and_day(z, g)) for g in gaps])
    at_gap, any_gap, curve = map(np.array, (at_gap, any_gap, curve))

    # unrelated pairs: random arrival times within O4c, and the distances of events with similar masses
    files = pd.read_csv(catalog)
    times = pd.to_datetime([e[2:] for e in files[files.run == "O4c"].event], format="%y%m%d_%H%M%S")
    span = (times.max() - times.min()).total_seconds() / 86400
    random_gap = 2 * (span - GAP) / span**2
    near = []
    for e in files.event:
        path = os.path.join(samples, e + ".npz")
        if os.path.exists(path):
            s = np.load(path)
            if 8.0 < np.median((s["mass_1"] * s["mass_2"]) ** 0.6 / (s["mass_1"] + s["mass_2"]) ** 0.2) < 11.0:
                near.append(np.median(s["luminosity_distance"]))
    near = np.array(near)
    spread = 2 * np.log(near[:, None] / near[None, :])[~np.eye(len(near), dtype=bool)]
    random_ratio = gaussian_kde(spread)

    rng = np.random.default_rng(0)
    d1, d2 = (np.load(os.path.join(samples, e + ".npz"))["luminosity_distance"] for e in (FIRST, SECOND))
    measured = 2 * np.log(rng.choice(d1, 20000) / rng.choice(d2, 20000))
    unrelated = np.maximum(random_ratio(measured), 1e-4)

    def compare(pop):
        weight = np.array([merger_rate(z, pop) for z in z_grid]) * np.gradient(z_grid)
        now, ever, gap_curve = weight @ at_gap, weight @ any_gap, weight @ curve
        gap_part = now.sum() / ever.sum() / random_gap
        loudness = np.mean(np.interp(measured, mid, now / now.sum() / (bins[1] - bins[0])) / unrelated)
        return gap_part, loudness, ever, gap_curve

    pop = Population(population)
    gap_part, loudness, ever, gap_curve = compare(pop)
    c = np.concatenate([[0], np.cumsum(0.5 * (gap_curve[1:] + gap_curve[:-1]) * np.diff(gaps))])
    others = [compare(Population(population, draw=int(i)))[:2] for i in rng.choice(pop.draws, 12, replace=False)]
    result = dict(
        M=gap_part * loudness,
        M_range_over_population_draws=[min(a * b for a, b in others), max(a * b for a, b in others)],
        gap_part=gap_part,
        loudness_part=loudness,
        lens_gap_days_5_50_95=np.interp([0.05, 0.5, 0.95], c / c[-1], gaps).tolist(),
        share_of_lens_pairs_with_second_copy_louder=ever[mid > 0].sum() / ever.sum(),
        share_of_lens_pairs_with_second_copy_3x_louder=ever[mid > np.log(3)].sum() / ever.sum(),
        events_with_similar_mass=len(near),
    )
    json.dump(result, open(out, "w"), indent=1, default=float)
    print(json.dumps(result, indent=1, default=float))


if __name__ == "__main__":
    main(*sys.argv[1:6])
