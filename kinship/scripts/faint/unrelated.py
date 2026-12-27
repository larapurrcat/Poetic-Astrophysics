"""What if the half-heard signal is a real merger, but an unrelated one?

  python unrelated.py SAMPLES_DIR STRAIN_DIR LISTS.csv LIVE.csv FAR.csv COPIES.csv TARGETS.txt PAIRS.csv TARGET SIGNAL --snr 8.3 --match -11.3

The odds in PAIRS.csv weigh a copy against everything in LVK's lists, and most of that is noise. If somebody else has shown
that the signal is a merger, a copy only has to compete with unrelated mergers: fewer than the noise signals, but more
alike. We plant random mergers of the catalog (random posterior sample, direction and orientation), as loud as the signal,
in real noise of the same observing run, and see how many match the target this well. --snr and --match come from closeup.py.
"""

import argparse
import multiprocessing as mp
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import pandas as pd

import copies
import match as M
import weigh

W = {}
SURE = 10.0  # louder mergers are all in the main catalog; there are (SURE / snr)^3 times as many above a lower snr
LONG = 14.0  # lighter mergers (chirp mass) last longer than the 8 s that we compare: no match


class Merger:
    """What copies.plant needs to know about the merger that it plants."""

    def __init__(self, target, name):
        self.duration, self.f = target.duration, target.f
        self.setup = 20.0, name[2:4] >= "23"  # the orientation is random, so the reference frequency does not matter


def matches(seed):
    a, lists, rng = W["a"], W["lists"], np.random.default_rng([5, seed])
    path = os.path.join(a.samples, a.target + ".npz")
    t = M.Target.cached(path, a.k, os.path.join(a.strain, "targets"))
    windows = lists[(lists.run == W["run"]) & ~lists.known & lists.name.isin(W["have"])]
    names, out = lists.name[lists.known & (lists.name != a.target)].to_numpy(), []
    for _ in range(a.n // 16):
        name = names[rng.integers(len(names))]
        with np.load(os.path.join(a.samples, name + ".npz")) as f:
            z = {k: f[k].astype(float) for k in (*M.NAMES, "chi_eff")}
        m1, m2 = np.median(z["mass_1"]), np.median(z["mass_2"])
        if (m1 * m2) ** 0.6 / (m1 + m2) ** 0.2 < LONG:
            out.append((a.snr, -np.inf))
            continue
        row = int(rng.integers(len(z["mass_1"])))
        for k, v in dict(ra=rng.uniform(0, 2 * np.pi), dec=np.arcsin(rng.uniform(-1, 1)), psi=rng.uniform(0, np.pi), theta_jn=np.arccos(rng.uniform(-1, 1)), phase=rng.uniform(0, 2 * np.pi)).items():
            z[k][row] = v
        while True:
            w = windows.iloc[rng.integers(len(windows))]
            rec = M.Recording(os.path.join(a.strain, w["name"] + ".npz"), w.gps - rng.uniform(36, 48))
            if len(rec.segment(t.duration)) >= W["detectors"]:
                break
        _, start = copies.plant(Merger(t, name), rec, row, z, a.snr, 1.0, rng)
        m = M.match(t, rec)
        best = max(M.loudest(rec, start)[0], m["snr"])
        out.append((best, m["lnz"] - best**2 / 2))
    return out


def main(a):
    lists, live = pd.read_csv(a.lists, low_memory=False), pd.read_csv(a.live)
    pair = pd.read_csv(a.pairs).set_index(["target", "name"]).loc[(a.target, a.signal)]
    chirp = {}
    for name in (x.strip() for x in open(a.targets) if x.strip()):
        with np.load(os.path.join(a.samples, name + ".npz")) as z:
            chirp[name] = np.median((z["mass_1"] * z["mass_2"]) ** 0.6 / (z["mass_1"] + z["mass_2"]) ** 0.2)
    assert chirp[a.target] > LONG, "only for heavy targets"
    run = lists.set_index("name").run[a.signal]
    W.update(a=a, lists=lists, run=run, detectors=int(pair.detectors), have={x[:-4] for x in os.listdir(a.strain) if x.endswith(".npz")})
    with mp.get_context("fork").Pool(a.procs) as pool:
        best, x = np.array([m for part in pool.map(matches, range(16), chunksize=1) for m in part]).T
    x = x[np.abs(best - a.snr) < 1]  # noise makes some of them louder or fainter than planned
    near = np.sum(np.abs(x - a.match) < a.width)
    alike = near / len(x) / (2 * a.width)
    days = ((live.end - live.start) / 86400)[(live.run == run) & (live.detectors >= 2)].sum()
    mergers = 3 * np.sum(lists.known & (lists.run == run) & (lists.snr > SURE)) / days * (SURE / a.snr) ** 3  # per day and ln(snr)
    shapes = weigh.Shapes(pd.read_csv(a.far), pd.read_csv(a.copies), lists, live, chirp)
    copy = np.interp(a.match, weigh.MATCH, shapes.copies(a.target, int(pair.detectors), np.log(a.snr)))
    odds = 10**pair.log10_copies_per_day * copy / (mergers * alike)
    print(f"{len(x)} unrelated mergers, {np.mean(x > a.match):.1%} match better than {a.match}; {near} within {a.width} of it")
    print(f"mergers of this loudness: {mergers:.2f} per day and ln(snr); copies: {10**pair.log10_copies_per_day:.2g}")
    print(f"p(match | copy) {copy:.3f}, p(match | unrelated merger) {alike:.4f}")
    print(f"odds that {a.signal} is a copy of {a.target}, if it is a merger: 1 to {1 / odds:.0f}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in "samples strain lists live far copies targets pairs target signal".split():
        p.add_argument(x)
    p.add_argument("--snr", type=float, required=True), p.add_argument("--match", type=float, required=True)
    p.add_argument("--width", type=float, default=1.5, help="unrelated mergers this close to the match count as equally alike")
    p.add_argument("-n", type=int, default=1600), p.add_argument("-k", type=int, default=256), p.add_argument("--procs", type=int, default=4)
    main(p.parse_args())
