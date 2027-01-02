"""Family history, a first look: could the heavier black hole of a rebel be the child of an earlier merger?

A black hole that was born in a merger spins at about 0.7, whatever its parents did, and its next partner is usually about half as
heavy. So for each of the seven we ask which story explains LVK's samples better:
  crowd    two black holes born from stars that met later: small spins, any direction, similar masses more common
  child    the same crowd, but the heavier one is the child of an earlier merger (spin 0.69 +- 0.1, partner about half as heavy)
  siblings two black holes born together: small spins, mostly along the orbit
How small "small spins" are is not known, so we try two sizes (half a bell curve, width 0.2 or 0.4). The answers say how many times
better one story fits. They do not yet count that children of mergers are rarer: about 1 in 7 pairs, in arXiv:2601.07908.

Usage: python family.py SAMPLES_DIR OUT.json
"""
import json, os, sys
import numpy as np
from scipy.stats import norm
from scorecard import EVENTS

Q = np.linspace(0.05, 1, 2000)
HOW_MANY_TIP = 0.14                                   # share of siblings that are tipped past the plane of the orbit


def bell(x, middle, width, lo, hi):
    return norm.pdf(x, middle, width) / (norm.cdf((hi - middle) / width) - norm.cdf((lo - middle) / width)) * ((x > lo) & (x < hi))


def small(a, width):
    return 2 * norm.pdf(a, 0, width) / (2 * norm.cdf(0.99 / width) - 1)


def along(c):
    return (1 - HOW_MANY_TIP) * bell(c, 1, 0.25, -1, 1) + HOW_MANY_TIP * (c < 0)


def even(f, q):
    return f(q) / (f(Q).sum() * (Q[1] - Q[0]))


def main(folder, out):
    res = {}
    for ev in EVENTS:
        d = np.load(os.path.join(folder, ev + ".npz"), allow_pickle=True)
        a1, a2, c1, c2, q = (d[k].astype(float) for k in ("a_1", "a_2", "cos_tilt_1", "cos_tilt_2", "mass_ratio"))
        start = even(lambda x: x ** -1.2 * (1 + x) ** 0.4, q)                         # LVK's starting assumption for the mass ratio
        ordinary, half = even(lambda x: x ** 1.5, q) / start, bell(q, 0.5, 0.15, 0.05, 1) / start
        row = {"spin of the heavier one, 5, 50, 95%": np.percentile(a1, [5, 50, 95]).round(2).tolist()}
        for width in (0.2, 0.4):
            crowd = small(a1, width) * small(a2, width) * ordinary
            child = bell(a1, 0.69, 0.1, 0, 0.99) * small(a2, width) * half
            siblings = crowd * along(c1) * along(c2) * 4
            row[f"small spins are {width}"] = {"child over crowd": round(float(child.mean() / crowd.mean()), 1),
                                               "crowd over siblings": round(float(crowd.mean() / siblings.mean()), 1),
                                               "samples that carry the crowd story": int(crowd.sum() ** 2 / (crowd ** 2).sum())}
        res[ev] = row
        print(ev, row)
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:3])
