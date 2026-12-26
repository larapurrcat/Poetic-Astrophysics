"""Turn a match into odds: rate of real copies that look like this, over the rate of chance matches that look like this.

odds = L x p(match | copy) / (N x p(match | chance))

  L   real copies per day at this time gap and loudness (simulated galaxy lenses and LVK's population model, rates.py)
  N   signals per day of this loudness in LVK's lists, while as many detectors were running
  p   how the match value is spread for planted copies (copies.py) and for signals too far away in time to be copies

  python weigh.py real LIBRARY.npz POPULATION.h5 SAMPLES_DIR STRAIN_DIR LISTS.csv LIVE.csv FAR.csv COPIES.csv TARGETS.txt OUT.csv
      before looking: what odds would real faint copies reach? Plants copies as galaxy lenses make them
  python weigh.py crowd (same arguments)
      before looking: the best odds that luck alone gives
  python weigh.py alike (same arguments)
      share of planted copies and of chance signals that match at least this well
  python weigh.py pairs (same arguments) --near NEAR.csv
      odds for every listed signal within 100 days of a target
  python weigh.py scale (same arguments) --planted PLANTED.csv
      are the odds on the right scale? Compares chance signals and planted copies that reach the same odds
"""

import argparse
import multiprocessing as mp
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")  # one thread per worker process, set before numpy loads
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import pandas as pd

import copies
import match as M
import rates as R

W = {}
MATCH = np.arange(-60.0, 6.01, 0.25)
SMOOTH = np.exp(-0.5 * ((MATCH[:, None] - MATCH) / 0.8) ** 2) / 0.8 / np.sqrt(2 * np.pi)
WIDTH = 0.08  # smoothing in ln(signal-to-noise)
BEST = 8.5  # signal-to-noise at which the match of planted copies is described
TAIL = 0.5  # beyond the last chance matches their number falls at least this fast (per unit of match)
ALIKE, LEND = 0.15, 0.25  # targets of similar mass (in ln) lend each other their chance matches, with this weight


def nearby(x, x0, width, need, weight=1.0):
    """Gaussian weights around x0; rare (loud) signals get a wider window, until enough others count."""
    while True:
        w = weight * np.exp(-0.5 * ((x - x0) / width) ** 2)
        if w.sum() >= need or width > 2:
            return w, width
        width *= 1.25


def clean(pairs, top):
    """The best template can only be as good as the best target; signals with broken recordings are left out."""
    r = pairs.copy()
    r["best"] = np.fmax(np.fmax(r.best, r.snr), r.name.map(top))
    r["match"] = r.lnz - r.best**2 / 2
    return r[(r.best <= r.listed_snr + 3) & (r.best > 5.5)]


class Shapes:
    """How matches are spread for copies and for luck, and how many signals are listed per day.

    All three depend on the number of detectors: one detector alone is fooled much more often than two or three.
    """

    def __init__(self, far, copies, lists, live, chirp):
        self.top = far.groupby("name").snr.max().to_dict()
        self.far = clean(far, self.top).merge(lists[["name", "run"]], on="name")
        self.chirp = {k: np.log(v) for k, v in chirp.items()}
        one = self.far.drop_duplicates("name")
        self.detectors = dict(zip(one.name, one.n_det))
        days = ((live.end - live.start) / 86400).groupby([live.run, live.detectors]).sum()
        self.per_day = {k: n / days[k] for k, n in one.groupby(["run", "n_det"]).size().items()}
        self.ln_best = {n: np.log(g.best.to_numpy()) for n, g in one.groupby("n_det")}
        self.chance_matches, self.kept = {n: self.sort(g) for n, g in self.far.groupby("n_det")}, {}
        self.describe(copies)

    @staticmethod
    def sort(g):
        g = g.sort_values("match", ascending=False)
        return g.target.to_numpy(), np.log(g.best.to_numpy()), g.match.to_numpy(), g.name.to_numpy()

    def describe(self, copies):
        """p(match | copy): one common shape, shifted by loudness, number of detectors and target."""
        c = copies[copies.lnz > -1e3].copy()
        c["best"] = np.maximum(c.best, c.snr)
        c["match"] = c.lnz - c.best**2 / 2
        c = c[(c.best > 6) & (c.best < 14)]
        ln_best = np.log(c.best / BEST)
        good = c.match > -20  # the trend with loudness, without the few that miss by far
        self.slope = np.polyfit(ln_best[good], c.match[good], 1)[0]
        x = c.match - self.slope * ln_best
        self.by_detectors = (x.groupby(c.n_det).median() - x.median()).to_dict()
        x = x - c.n_det.map(self.by_detectors)
        # each target has its own typical loss, shrunk towards the common value
        self.by_target = {t: (g.median() - x.median()) * len(g) / (len(g) + 8) for t, g in x.groupby(c.target)}
        x = x - c.target.map(self.by_target)
        self.copy = np.exp(-0.5 * ((MATCH[:, None] - x.to_numpy()) / 0.8) ** 2).mean(1) / 0.8 / np.sqrt(2 * np.pi)

    def copies(self, target, n_det, ln_best):
        shift = self.by_target.get(target, 0.0) + self.by_detectors[n_det] + self.slope * (ln_best - np.log(BEST))
        return np.interp(MATCH - shift, MATCH, self.copy)

    def listed(self, run, n_det, ln_best):
        """Listed signals per day and per unit ln(signal-to-noise), while n_det detectors are running."""
        w, width = nearby(self.ln_best[n_det], ln_best, WIDTH / 2, 30)
        return self.per_day[run, n_det] * w.mean() / width / np.sqrt(2 * np.pi)

    def lent(self, target, n_det):
        """Chance matches that count for this target: its own, and with less weight those of targets of similar mass."""
        if (target, n_det) not in self.kept:
            t, x, m, name = self.chance_matches[n_det]
            far = np.array([self.chirp[k] for k in t]) - self.chirp[target]
            w = np.where(t == target, 1.0, LEND * np.exp(-0.5 * (far / ALIKE) ** 2))
            keep = w > 0.02
            _, first = np.unique(name[keep], return_index=True)  # best match of every signal
            new = np.zeros(keep.sum())
            new[first] = 1
            self.kept[target, n_det] = x[keep], m[keep], w[keep], new
        return self.kept[target, n_det]

    def chance(self, target, n_det, ln_best):
        """p(match | luck) for signals about this loud."""
        x, m, w, new = self.lent(target, n_det)
        w, _ = nearby(x, ln_best, WIDTH, 150, w)
        k = np.round((np.clip(m, MATCH[0], MATCH[-1]) - MATCH[0]) / (MATCH[1] - MATCH[0])).astype(int)
        p = SMOOTH @ np.bincount(k, w, len(MATCH)) / w.sum()
        i = min(np.searchsorted(np.cumsum(w * new), 4.0), len(m) - 1)  # trust the data down to the fourth best signal
        above = MATCH > m[i]
        p[above] = np.maximum(p[above], w[: i + 1].sum() / w.sum() * TAIL * np.exp(-TAIL * (MATCH[above] - m[i])))
        return p

    def gain(self, target, n_det, ln_best):
        """ln of p(match | copy) / p(match | luck) on the MATCH grid, never falling for better matches."""
        key = target, n_det, round(ln_best, 2)
        if key not in self.kept:
            with np.errstate(divide="ignore"):
                g = np.log(self.copies(target, n_det, key[2])) - np.log(self.chance(target, n_det, key[2]))
            g[MATCH < -30] = -20
            self.kept[key] = np.maximum.accumulate(np.nan_to_num(g, nan=-20, neginf=-20, posinf=20))
        return self.kept[key]


def lens_rate(m, prior):
    """Copies per day and per unit ln(loudness) for the samples, turn and loudness that the recording prefers."""
    x = np.clip((m["ln_loudness"] - M.LN_A[0]) / (M.LN_A[1] - M.LN_A[0]), 0, len(M.LN_A) - 1.001)
    j = x.astype(int)
    at = np.take_along_axis(prior, j[..., None], 2)[..., 0] * (1 - x + j) + np.take_along_axis(prior, j[..., None] + 1, 2)[..., 0] * (x - j)
    return 2 * np.sum(m["weights"] * at)


def weigh(job):
    """Odds of the given pairs of one target on a grid of time gaps, and at their own gap."""
    name, rows = job
    a, shapes, model = W["a"], W["shapes"], W["model"]
    path = os.path.join(a.samples, name + ".npz")
    t = M.Target.cached(path, a.k, os.path.join(a.strain, "targets"))
    model.attach(t, path)
    priors = {sign: [model.prior(t, sign * g) for g in R.GAPS] for sign in (1, -1)}
    out, curves = [], []
    for r in rows.itertuples():
        g = np.interp(r.match, MATCH, shapes.gain(name, r.n_det, np.log(r.best))) / np.log(10)
        n = np.log10(shapes.listed(r.run, r.n_det, np.log(r.best)))
        after = r.gap_days > 0
        m = M.match(t, M.Prepared(os.path.join(a.strain, "ready", r.name + ".npz"), r.gps), after, keep=True)
        curve = np.log10([lens_rate(m, p) + 1e-30 for p in priors[1 if after else -1]])
        rate = np.interp(np.log(abs(r.gap_days)), np.log(R.GAPS), curve)
        out.append((name, r.name, r.gap_days, r.n_det, r.best, r.match, rate, n, g, rate - n + g))
        curves.append(curve - n + g)
    return name, out, np.array(curves).reshape(len(out), len(R.GAPS))


COLUMNS = "target name gap_days detectors best match log10_copies_per_day log10_listed_per_day log10_gain log10_odds".split()


def usable(pairs):
    lists = W["lists"][["name", "gps", "run", "p_astro"]]
    return clean(pairs, W["shapes"].top).drop(columns="run", errors="ignore").merge(lists, on="name")


def real(name):
    """Second copies of one target as galaxy lenses make them, planted in real noise and weighed like listed signals."""
    a, shapes, model = W["a"], W["shapes"], W["model"]
    path = os.path.join(a.samples, name + ".npz")
    z = dict(np.load(path))
    whole = M.Target.cached(path, 4 * a.k, os.path.join(a.strain, "targets"))
    source, judge = whole.part(0, 2), whole.part(1, 2)  # copies are made from one half of the samples, judged with the other
    model.attach(source, path), model.attach(judge, path)
    gaps, step = R.GAPS[R.GAPS < 100], M.LN_A[1] - M.LN_A[0]
    d_gap = np.log(gaps[1] / gaps[0])
    rate = np.array([[model.prior(source, sign * g) * g for g in gaps] for sign in (1, -1)])  # sign, gap, turn, sample, loudness
    rng, rows = np.random.default_rng([11, *name.encode()]), []
    windows = copies.same_run(W["lists"][~W["lists"].known], float(np.median(z["geocent_time"])))
    while len(rows) < a.n:
        w = windows.iloc[rng.integers(len(windows))]
        rec = M.Recording(os.path.join(a.strain, w["name"] + ".npz"), w.gps - rng.uniform(36, 48))
        if not rec.segment(source.duration):
            continue
        heard = M.match(source, rec, keep=True)["heard"]  # signal-to-noise of every sample at the target's own loudness
        loud = heard[:, None] * np.exp(M.LN_A)
        p = np.cumsum(rate * ((loud > a.loudness[0]) & (loud < a.loudness[1])))
        sign, g, turn, k, j = np.unravel_index(np.searchsorted(p, rng.uniform() * p[-1]), rate.shape)
        after, gap = sign == 0, gaps[g] * np.exp(rng.uniform(-0.5, 0.5) * d_gap)
        snr = heard[k] * np.exp(M.LN_A[j] + rng.uniform(-0.5, 0.5) * step)
        start = copies.plant(source, rec, int(source.rows[k]), z, snr, (1j if after else -1j) ** int(turn), rng)[1]
        m = M.match(judge, rec, after, keep=True)
        best = max(M.loudest(rec, start)[0], m["snr"])
        match = m["lnz"] - best**2 / 2
        gain = np.interp(match, MATCH, shapes.gain(name, m["n_det"], np.log(best))) / np.log(10)
        found = np.log10(lens_rate(m, model.prior(judge, gap if after else -gap)) + 1e-30)
        odds = found - np.log10(shapes.listed(w.run, m["n_det"], np.log(best))) + gain
        number = p[-1] * step * d_gap / len(heard) / a.n
        rows.append((name, w["name"], gap if after else -gap, int(turn), m["n_det"], snr, best, match, gain, odds, number))
    return rows


def recording_then(live, gps):
    """How many detectors were recording at these times."""
    live = live.sort_values("start")
    i = np.searchsorted(live.start.to_numpy(), gps, side="right") - 1
    inside = (i >= 0) & (gps < live.end.to_numpy()[np.maximum(i, 0)])
    return np.where(inside, live.detectors.to_numpy()[np.maximum(i, 0)], 0)


def main_real(a):
    names = [x.strip() for x in open(a.targets) if x.strip()]
    with mp.get_context("fork").Pool(a.procs) as pool:
        rows = [r for part in pool.imap_unordered(real, names, chunksize=1) for r in part]
    r = pd.DataFrame(rows, columns="target window gap_days turn detectors planted_snr best match log10_gain log10_odds expected".split())
    when = r.target.map({n: float(np.median(np.load(os.path.join(a.samples, n + ".npz"))["geocent_time"])) for n in names})
    r["detectors_then"] = recording_then(W["live"], (when + r.gap_days * 86400).to_numpy())
    r.round(6).to_csv(a.out, index=False)
    heard = r[r.detectors_then > 0].sort_values("log10_odds")
    print(f"real copies expected with a signal-to-noise ratio of {a.loudness[0]} to {a.loudness[1]}: {r.expected.sum():.4f}, while a detector was recording: {heard.expected.sum():.4f}")
    q = np.interp([0.1, 0.5, 0.9], np.cumsum(heard.expected) / heard.expected.sum(), heard.log10_odds)
    print(f"their typical odds: 1 to {10 ** -q[1]:.3g} (10% to 90%: 1 to {10 ** -q[0]:.3g}, 1 to {10 ** -q[2]:.3g})")
    for x, label in ((-2, "1 to 100"), (0, "1 to 1")):
        print(f"better than {label}: {np.sum(heard.expected * (heard.log10_odds > x)) / heard.expected.sum():.1%}")


def main_alike(a):
    """Share of signals that match at least this well: planted copies, and luck around heavy and light targets."""
    c = pd.read_csv(a.copies)
    c["best"] = np.maximum(c.best, c.snr)
    c["match"] = c.lnz - c.best**2 / 2
    far = W["shapes"].far
    chirp = np.exp(far.target.map(W["shapes"].chirp))
    groups = dict(copies=c, heavy=far[chirp > 35], light=far[chirp < 20], one_detector=far[far.n_det == 1], more_detectors=far[far.n_det > 1])
    groups = {k: g.match[(g.best > 7.5) & (g.best < 10)].to_numpy() for k, g in groups.items()}
    x = np.arange(-30, 0.01, 0.25)
    pd.DataFrame(dict(match=x, **{k: [np.mean(m > v) for v in x] for k, m in groups.items()})).round(6).to_csv(a.out, index=False)
    print("signals:", {k: len(m) for k, m in groups.items()})


def swaps(a):
    """What may stand in for the signals near a target: random ones from another time that were heard by as many detectors
    in the same observing run (or in all of O3 or O4, if there are fewer than 100). The time gaps stay.

    Yields for every target, number of detectors and run: the gaps (as places on the grid R.GAPS), the number of signals
    to draw from, and the loudness and the odds at every gap of those that match well enough to matter."""
    shapes, lists = W["shapes"], W["lists"]
    far = usable(pd.read_csv(a.far))
    close, kept = far[far.match > a.cut], a.curves or os.path.splitext(a.out)[0] + "_curves.npz"
    if not os.path.exists(kept):  # this takes minutes, the rest only seconds
        with mp.get_context("fork").Pool(a.procs) as pool:
            np.savez(kept, **{n: c for n, _, c in pool.imap_unordered(weigh, list(close.groupby("target")), chunksize=1)})
    curves = dict(np.load(kept))
    half = lists[~lists.known & ~lists.vetoed & lists.name.isin(shapes.detectors)]
    detectors = half.name.map(shapes.detectors)
    in_run = far.groupby(["target", "n_det", "run"]).size()
    in_era = far.groupby(["target", "n_det", far.run.str[:2]]).size()
    grid = np.log(R.GAPS)
    for name, rows in close.groupby("target"):
        with np.load(os.path.join(a.samples, name + ".npz")) as z:
            gaps = np.abs(half.gps - np.median(z["geocent_time"])) / 86400
        for (n, run), x in np.log(np.maximum(gaps[gaps < 100], R.GAPS[0])).groupby([detectors, half.run]):
            at = np.clip((x.to_numpy() - grid[0]) / (grid[1] - grid[0]), 0, len(grid) - 1.001)
            count, like = in_run.get((name, n, run), 0), rows.run == run
            if count < 100:
                count, like = in_era.get((name, n, run[:2]), 0), rows.run.str[:2] == run[:2]
            like = (like & (rows.n_det == n)).to_numpy()
            yield at, count, rows.best.to_numpy()[like], curves[name][like]


def main_crowd(a):
    """What luck alone gives: 1,000 mock searches in which every signal near a target is swapped for a random one."""
    groups = [(at, count, c) for at, count, _, c in swaps(a)]
    rng, best, total, leads = np.random.default_rng(3), [], [], []
    for _ in range(a.mocks):
        odds = [np.array([-30.0])]
        for at, n, c in groups:
            pick = rng.integers(max(n, 1), size=len(at))
            hit = pick < len(c)
            i, f, c = at[hit].astype(int), at[hit] % 1, c[pick[hit]]
            odds.append(c[np.arange(len(i)), i] * (1 - f) + c[np.arange(len(i)), i + 1] * f)
        odds = np.concatenate(odds)
        best.append(odds.max()), total.append(np.sum(10**odds)), leads.append(np.sum(odds > -2))
    r = pd.DataFrame(dict(best=best, sum=np.log10(total), leads=leads)).round(3)
    r.to_csv(a.out, index=False)
    q = np.percentile(r.best, [5, 50, 95])
    print(f"best pair by luck: 1 to {10 ** -q[1]:.3g} (from 1 to {10 ** -q[0]:.3g} to 1 to {10 ** -q[2]:.3g} in 90% of cases)")
    print(f"leads (better than 1 to 100) by luck: {np.mean(leads):.2f} on average, at least one in {np.mean(np.array(leads) > 0):.1%}")


def main_scale(a):
    """Are the odds on the right scale? If they were exact, the number of copies over the number of chance signals with
    odds of about x would be x."""
    low, high = a.loudness
    edges = np.arange(-5, 0.01, 0.5)
    chance = np.zeros(len(edges) - 1)
    for at, count, best, c in swaps(a):
        keep = (best > low) & (best < high)
        if count and keep.any():
            i, f = at.astype(int), at % 1
            chance += np.histogram(c[keep][:, i] * (1 - f) + c[keep][:, i + 1] * f, edges)[0] / count
    r = pd.read_csv(a.planted)
    r = r[(r.detectors_then > 0) & (r.best > low) & (r.best < high)]
    copies = np.histogram(r.log10_odds, edges, weights=r.expected)[0]
    r = pd.DataFrame(dict(log10_odds=edges[:-1] + 0.25, chance_signals=chance, copies=copies))
    with np.errstate(divide="ignore"):
        r["log10_ratio"] = np.log10(copies / chance)
    r.round(6).to_csv(a.out, index=False)
    print(r.round(4).to_string(index=False))


def main_pairs(a):
    near = pd.read_csv(a.near)
    good = usable(near)
    print(f"{len(near)} pairs compared, {near.name.nunique()} signals; left out {near.name.nunique() - good.name.nunique()} signals")
    with mp.get_context("fork").Pool(a.procs) as pool:
        rows = [r for _, part, _ in pool.imap_unordered(weigh, list(good[good.match > a.cut].groupby("target")), chunksize=1) for r in part]
    r = pd.DataFrame(rows, columns=COLUMNS).sort_values("log10_odds", ascending=False).round(4)
    r.to_csv(a.out, index=False)
    print(r.head(15).to_string(index=False))
    print(f"{len(r)} pairs weighed; sum of all odds {np.sum(10**r.log10_odds):.3g}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    s = p.add_subparsers(required=True)
    for job, run in (("real", main_real), ("alike", main_alike), ("crowd", main_crowd), ("pairs", main_pairs), ("scale", main_scale)):
        c = s.add_parser(job)
        for name in "library population samples strain lists live far copies targets out".split():
            c.add_argument(name)
        c.add_argument("-k", type=int, default=256), c.add_argument("--procs", type=int, default=4)
        c.add_argument("--cut", type=float, default=-17.0, help="pairs that match worse are not weighed")
        c.set_defaults(run=run)
        if job == "real":
            c.add_argument("-n", type=int, default=16, help="copies per target")
        if job in ("real", "scale"):
            c.add_argument("--loudness", type=float, nargs=2, default=(7.5, 10.0), help="range of signal-to-noise ratios")
        if job in ("crowd", "scale"):
            c.add_argument("--curves", help="odds of the far signals at every gap, kept from an earlier run (OUT_curves.npz)")
        if job == "crowd":
            c.add_argument("--mocks", type=int, default=1000)
        if job == "scale":
            c.add_argument("--planted", required=True)
        if job == "pairs":
            c.add_argument("--near", required=True)
    a = p.parse_args()
    chirp = {}
    for name in (x.strip() for x in open(a.targets) if x.strip()):
        with np.load(os.path.join(a.samples, name + ".npz")) as z:
            chirp[name] = np.median((z["mass_1"] * z["mass_2"]) ** 0.6 / (z["mass_1"] + z["mass_2"]) ** 0.2)
    lists = pd.read_csv(a.lists, low_memory=False)
    W.update(a=a, lists=lists, live=pd.read_csv(a.live), model=R.CopyRate(a.library, a.population))
    W["shapes"] = Shapes(pd.read_csv(a.far), pd.read_csv(a.copies), lists, W["live"], chirp)
    a.run(a)
