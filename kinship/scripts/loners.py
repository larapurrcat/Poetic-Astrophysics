"""Rank the loneliest mergers: how crowded is the neighbourhood each merger lives in?

Build "the crowd": every other event's posterior samples, stacked with equal weight per event, in the
intrinsic, source-frame space x = (ln m1_source, mass ratio q, chi_eff). Sky position and distance are left
out because they say where the merger happened, not what it is. For event i,
    crowd density  D_i = E_{x ~ posterior_i} [ crowd_without_i(x) ]
i.e. the average density of the other mergers at the places event i could be. Because it averages over
event i's own posterior, a sharply measured but ordinary event is not mistaken for a loner.
Loneliness = -log10(D_i / median D). We also report it per axis (mass, mass ratio, spin) to say *why*
an event is lonely. Note: this is lonely relative to the *observed* catalog (heavy mergers are seen
from farther away), not to the true population.

usage: python loners.py OUT.csv DIR [DIR ...]   (later folders override earlier ones, as pair_scores.py)
"""
import glob, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import overlap as O

AXES = ["ln_m1_source", "q", "chi_eff"]
N_CROWD, N_EVAL = 150, 200

def features(cols):
    m1 = cols.get("mass_1_source"); m2 = cols.get("mass_2_source")
    if m1 is None:
        z = cols["redshift"]; m1 = cols["mass_1"] / (1 + z); m2 = cols["mass_2"] / (1 + z)
    q = np.minimum(m2 / m1, m1 / m2)
    return np.column_stack([np.log(np.maximum(m1, m2)), q, cols["chi_eff"]])

def kde_sum(points, centres, h):
    """sum over centres of the Gaussian kernel (diag bandwidth h) evaluated at each point"""
    out = np.zeros(len(points)); norm = 1 / np.prod(np.sqrt(2 * np.pi) * h)
    for i in range(0, len(centres), 4000):
        c = centres[i:i + 4000]
        d2 = (((points[:, None, :] - c[None, :, :]) / h) ** 2).sum(-1)
        out += np.exp(-0.5 * d2).sum(1)
    return out * norm

if __name__ == "__main__":
    out, dirs = sys.argv[1], sys.argv[2:]
    paths = {}
    for d in dirs:
        for p in sorted(glob.glob(os.path.join(d, "GW*.npz"))):
            paths[os.path.basename(p)[:-4]] = p
    rng = np.random.default_rng(7)
    names, crowd, evals, med = [], [], [], {}
    for e, p in sorted(paths.items()):
        meta, cols, _ = O.load(p, n=10 ** 9)
        F = features(cols); F = F[np.all(np.isfinite(F), 1)]
        names.append(e)
        crowd.append(F[rng.choice(len(F), N_CROWD, replace=len(F) < N_CROWD)])
        evals.append(F[rng.choice(len(F), N_EVAL, replace=len(F) < N_EVAL)])
        med[e] = dict(m1_source=float(np.exp(np.median(F[:, 0]))), q=float(np.median(F[:, 1])), chi_eff=float(np.median(F[:, 2])))
    C = np.concatenate(crowd); N = len(names)
    h = C.std(0) * len(C) ** (-1 / (C.shape[1] + 4))  # Scott's rule on the stacked crowd
    rows = []
    for i, e in enumerate(names):
        tot = kde_sum(evals[i], C, h) - kde_sum(evals[i], crowd[i], h)  # leave event i out
        D = tot.mean() / ((N - 1) * N_CROWD)
        r = dict(event=e, crowd_density=D, **med[e])
        for k, ax in enumerate(AXES):  # 1-D version: lonely along this axis alone
            t1 = kde_sum(evals[i][:, [k]], C[:, [k]], h[[k]]) - kde_sum(evals[i][:, [k]], crowd[i][:, [k]], h[[k]])
            r["density_" + ax] = t1.mean() / ((N - 1) * N_CROWD)
        rows.append(r)
    df = pd.DataFrame(rows)
    df["loneliness"] = -np.log10(df.crowd_density / df.crowd_density.median())
    for ax in AXES:
        df["lonely_" + ax] = -np.log10(df["density_" + ax] / df["density_" + ax].median())
    df["most_unusual_axis"] = df[["lonely_" + a for a in AXES]].idxmax(1).str.replace("lonely_", "")
    df.sort_values("loneliness", ascending=False).to_csv(out, index=False)
    print(df.sort_values("loneliness", ascending=False).head(25)[["event", "loneliness", "m1_source", "q", "chi_eff", "most_unusual_axis"]].to_string(index=False))
