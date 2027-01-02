"""Would LVK's crowds make as few suspects as we see?

mirror_universe.py makes up catalogues in which nobody spins backwards. This does the same with LVK's two published crowds, wrong-way spinners included. Every
made-up catalogue takes one draw of the fitted crowd and gives each of the 297 mergers a spin from it, corrected for what the detectors miss. Then noise pushes
each measurement to either side, and we count who passes the cut that picked our seven (odds above 10 to 1 for below zero, better than even for below -0.1).

How far does noise push? We read it off each merger's own likelihood in three ways: its whole spread, as in mirror_universe.py, its middle 68%, and the width of its
core (where the fit is within half a unit of the best one). All three assume that noise pushes as far down as up, which is a simplification: spin and mass ratio pull
on each other, and the mass ratio ends at one.

Usage: python crowd_test.py LIKELIHOODS.npz ChiEffMixture_VarCut1.h5 GTWOU_DIR pdet_chi.npz OUT.json      (about a minute)
"""
import json, os, sys
import numpy as np
from census import build_pe_prior, load_population, pop_pdf, XS
from crowd_odds import gtwou_pdf

SKIES, EDGES = 4000, [12, 20, 45]
NAMES = ["A_lt12", "B_12_20", "C_20_45", "D_gt45"]                              # LVK's mass ranges in pdet_chi.npz
N, STEP = len(XS), XS[1] - XS[0]


def widths(L):
    """Middle and width of a likelihood, read in three ways."""
    L = L / L.sum()
    mean = (L * XS).sum()
    level, a = L > L.max() * np.exp(-0.5), int(np.argmax(L))
    b = a
    while a > 0 and level[a - 1]:
        a -= 1
    while b < N - 1 and level[b + 1]:
        b += 1
    low, middle, high = np.interp([0.1587, 0.5, 0.8413], np.cumsum(L), XS)
    return {"whole spread": (mean, np.sqrt((L * (XS - mean) ** 2).sum())), "middle 68%": (middle, (high - low) / 2), "core": ((XS[a] + XS[b]) / 2, (XS[b] - XS[a]) / 2)}


def main(likelihoods, mixture_file, gtwou_dir, pdet_file, out):
    z, rng = np.load(likelihoods), np.random.default_rng(29)
    keep = z["m2"] > 3
    fits, m1, q = z["L"][keep], z["m1"][keep], z["q"][keep]
    prior, pdet = build_pe_prior(ndraw=1_000_000), dict(np.load(pdet_file))
    mixture, gtwou = load_population(mixture_file), dict(np.load(os.path.join(gtwou_dir, "GTwoU_VarCut1_draws.npz")))
    x = np.linspace(-0.995, 0.995, 200)
    slide = np.arange(-(N - 1), N)
    at = np.arange(N)[None] - slide[:, None]
    there = (at >= 0) & (at < N)
    worlds, noises = ("nobody spins backwards", "ChiEffMixture", "GTwoU"), ("whole spread", "middle 68%", "core")
    many = {(w, n): np.zeros((4, SKIES), int) for w in worlds for n in noises}
    best = {(w, n): np.full(SKIES, -9.0) for w in worlds for n in noises}
    seen, strongest = np.zeros(4, int), -9.0
    draw = {w: rng.integers(0, 10 ** 6, SKIES) for w in worlds}
    for L, m, ratio in zip(fits, m1, q):
        post = np.where(there, L[np.clip(at, 0, N - 1)], 0.0) * prior(np.full_like(XS, ratio), XS)
        total = np.maximum(post.sum(1), 1e-300)
        below, clearly = post[:, XS < 0].sum(1) / total, post[:, XS < -0.1].sum(1) / total
        odds = np.where(clearly > 0.5, np.log(np.maximum(below, 1e-9) / np.maximum(1 - below, 1e-9)), -9.0)
        g = int(np.digitize(m, EDGES))
        real = slide == 0
        seen[g] += int(odds[real][0] > np.log(10))
        strongest = max(strongest, odds[real][0])
        good = np.isfinite(pdet[NAMES[g]])
        ear = np.interp(x, pdet["centers"][good], pdet[NAMES[g]][good])
        crowds = {"ChiEffMixture": pop_pdf(*mixture, np.full_like(x, m), x), "GTwoU": gtwou_pdf(gtwou, m, x)}
        crowds["nobody spins backwards"] = crowds["ChiEffMixture"] * (x >= 0)
        for w in worlds:
            c = np.cumsum(crowds[w] * ear, 1)
            c /= c[:, -1:]
            u = rng.uniform(size=SKIES)
            spin = x[(c[draw[w] % len(c)] < u[:, None]).sum(1).clip(0, len(x) - 1)] + rng.uniform(-0.5, 0.5, SKIES) * (x[1] - x[0])
            for n in noises:
                middle, width = widths(L)[n]
                s = np.clip(np.round((spin + rng.normal(0, width, SKIES) - middle) / STEP).astype(int), slide[0], slide[-1]) - slide[0]
                many[w, n][g] += odds[s] > np.log(10)
                best[w, n] = np.maximum(best[w, n], odds[s])
    res = {"mergers": len(m1), "suspects seen": int(seen.sum()), "seen by mass (below 12, 12-20, 20-45, above 45 suns)": seen.tolist(), "made-up catalogues": SKIES}
    for w in worlds:
        res[w] = {}
        for n in noises:
            t = many[w, n].sum(0)
            res[w][f"noise by the {n}"] = {"suspects, on average": round(float(t.mean()), 1), "5% and 95%": np.quantile(t, [0.05, 0.95]).tolist(),
                                           "chance of at least as many as seen": round(float((t >= seen.sum()).mean()), 4), "chance of at most as many as seen": round(float((t <= seen.sum()).mean()), 4),
                                           "by mass, on average": many[w, n].mean(1).round(1).tolist(), "chance that the strongest is at least as strong as GW241110": round(float((best[w, n] >= strongest).mean()), 3)}
            print(f"{w:24s} noise by the {n:12s}: {t.mean():5.1f} suspects ({np.quantile(t, 0.05):.0f} to {np.quantile(t, 0.95):.0f}), we see {seen.sum()}")
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
