"""Does an answer of rounds.py lean on a few lucky throws?

Every throw counts by how well it fits, divided by how hard we looked there. If a place fits well but we hardly looked, one lucky throw can carry a big
part of the answer. The largest counts of a run tell how bad that can get: their tail follows a Pareto law, and its shape k says how heavy it is
(Vehtari, Simpson, Gelman, Yao and Gabry, "Pareto smoothed importance sampling", arXiv 1507.02646). Below 0.5 all is well, up to 0.7 the answer can be
used, above that it leans on luck and the run should be longer. The same law gives a second answer in which no throw is luckier than the tail allows.

This cannot see a place that no throw has ever hit. For that we need a second run that looks elsewhere (corner.py).

Usage: python tail_check.py OUT.csv RUN_DIR [RUN_DIR ...]      (runs of measure.py)
"""
import csv, json, pathlib, sys
import numpy as np


def pareto(x):
    """Shape k and scale of a Pareto law for the sorted numbers X (Zhang and Stephens 2009, pulled a little towards 0.5 as Vehtari and others do)."""
    n = len(x)
    m = 30 + int(n ** 0.5)
    b = (1 - np.sqrt(m / (np.arange(1, m + 1) - 0.5))) / 3 / x[int(n / 4 + 0.5) - 1] + 1 / x[-1]
    k = np.log1p(-b[:, None] * x).mean(1)
    fit = n * (np.log(-b / k) - k - 1)
    w = 1 / np.exp(fit[None] - fit[:, None]).sum(1)
    b = (b * w).sum() / w.sum()
    k = np.log1p(-b * x).mean()
    return (k * n + 5) / (n + 10), -k / b


def smooth(w):
    """Replaces the largest counts by what the Pareto law expects of them. Returns k and the new counts."""
    n = len(w)
    m = int(min(0.2 * n, 3 * np.sqrt(n)))
    order = np.argsort(w)
    tail, cut = order[-m:], w[order[-m - 1]]
    k, scale = pareto(w[tail] - cut)
    new = w.copy()
    new[tail] = np.minimum(cut + scale / k * ((1 - (np.arange(m) + 0.5) / m) ** -k - 1), w.max())
    return k, new / new.sum()


def main(out, *runs):
    rows = []
    for run in map(pathlib.Path, runs):
        d = np.load(run / "samples.npz")
        w, chi = d["weights"] / d["weights"].sum(), d["chi_eff"]
        k, v = smooth(w)
        rows.append({"run": run.name, "event": json.load(open(run / "result.json"))["event"], "independent samples": round(1 / np.sum(w ** 2)), "largest single share": round(w.max(), 4), "k": round(k, 2),
                     "backwards": round(w[chi < 0].sum(), 4), "backwards, smoothed": round(v[chi < 0].sum(), 4),
                     "clearly backwards": round(w[chi < -0.1].sum(), 4), "clearly backwards, smoothed": round(v[chi < -0.1].sum(), 4)})
    with open(out, "w", newline="") as fh:
        table = csv.DictWriter(fh, rows[0], lineterminator="\n")
        table.writeheader()
        table.writerows(rows)
    k = np.array([r["k"] for r in rows])
    print(f"{len(rows)} runs, k: half of them below {np.median(k):.2f}, highest {k.max():.2f}, above 0.7: {', '.join(r['run'] for r in rows if r['k'] > 0.7) or 'none'}")


if __name__ == "__main__":
    main(*sys.argv[1:])
