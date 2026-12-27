"""Compare every target with every half-heard signal.

  python search.py best STRAIN_DIR TRIGGERS.csv BEST.csv
      the best template of any kind for every listed signal (local search from LVK's own template)
  python search.py pairs SAMPLES_DIR STRAIN_DIR TRIGGERS.csv BEST.csv TARGETS.txt OUT.csv --window far
      far:  signals more than 100 days away from the target, which cannot be copies. They show what luck does.
      near: signals within 100 days. Not to be run before the rules are written down.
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

import match as M

W = {}
NEAR = 100.0  # days
CLOSE, FINE = -19.0, 4  # pairs that match better than this are repeated with four times as many samples


def table(paths, strain):
    t = pd.concat([pd.read_csv(x) for x in paths.split(",")], ignore_index=True)
    have = {x[:-4] for x in os.listdir(strain) if x.endswith(".npz") and ".tmp" not in x}
    return t[t.name.isin(have)].reset_index(drop=True)


def recording(name, gps):
    ready = os.path.join(W["a"].strain, "ready", name + ".npz")
    if not os.path.exists(ready):
        os.makedirs(os.path.dirname(ready), exist_ok=True)
        M.Prepared.save(M.Recording(os.path.join(W["a"].strain, name + ".npz"), gps), ready + f".{os.getpid()}.npz")
        os.replace(ready + f".{os.getpid()}.npz", ready)
    return M.Prepared(ready, gps)


def best_of(job):
    name, gps, starts = job
    rec = recording(name, gps)
    n = max((len(rec.segment(d)) for d in (8, 16)), default=0) if rec.dets else 0
    if not n:
        return name, 0, np.nan, np.nan, np.nan, np.nan
    r = max(M.loudest(rec, s) for s in starts)
    return name, n, *r


def best(a):
    t = table(a.triggers, a.strain)
    done = pd.read_csv(a.out) if os.path.exists(a.out) else None
    if done is not None:
        t = t[~t.name.isin(done.name)]
    jobs, light = [], []
    for r in t.itertuples():
        if np.isfinite(r.m1):
            m1, m2 = max(r.m1, r.m2), min(r.m1, r.m2)
            chirp = (m1 * m2) ** 0.6 / (m1 + m2) ** 0.2
            if chirp < 5:  # far lighter than any target: keep LVK's own number
                light.append((r.name, 2, r.mf_snr, chirp, m2 / m1, r.s1z))
                continue
            starts = [(chirp, m2 / m1, (m1 * r.s1z + m2 * r.s2z) / (m1 + m2))]
        else:  # cWB gives only a rough chirp mass
            c = np.clip(r.mchirp, 6, 120)
            starts = [(c * s, 0.7, 0.0) for s in (0.6, 0.8, 1.0, 1.3, 1.8)]
        jobs.append((r.name, r.gps, starts))
    with mp.get_context("fork").Pool(a.procs) as pool:
        rows = pool.map(best_of, jobs, chunksize=8)
    r = pd.concat([done, pd.DataFrame(rows + light, columns="name n_det best best_chirp best_q best_spin".split())])
    r.round(4).to_csv(a.out, index=False)
    print(len(r), "signals,", (r.n_det == 0).sum(), "without usable recordings")


def one_target(job):
    """Every signal in the chosen window against one block of targets (recordings are read once per block)."""
    names = job
    load = lambda n, k: M.Target.cached(os.path.join(W["a"].samples, n + ".npz"), k, os.path.join(W["a"].strain, "targets"))
    targets, fine = [load(n, W["a"].k) for n in names], {n: load(n, FINE * W["a"].k) for n in names}
    t, rows = W["triggers"], []
    for r in t.itertuples():
        todo = [(x, (r.gps - W["gps"][x.name]) / 86400) for x in targets]
        todo = [(x, g) for x, g in todo if (abs(g) > NEAR) == (W["a"].window == "far")]
        if W["a"].keep < 1:
            todo = [v for v in todo if hash_share(v[0].name, r.name) < W["a"].keep]
        if not todo:
            continue
        rec = recording(r.name, r.gps)
        for x, g in sorted(todo, key=lambda v: v[0].duration):
            m = M.match(x, rec, after=g > 0)
            if m["n_det"] and m["lnz"] - max(r.best, m["snr"]) ** 2 / 2 > CLOSE:
                m = M.match(fine[x.name], rec, after=g > 0)
            if m["n_det"]:
                rows.append((x.name, r.name, round(g, 4), m["n_det"], m["lnz"], m["snr"], m["loudness"], m["n_eff"]))
    return rows


def hash_share(*names):
    import zlib

    return zlib.crc32("+".join(names).encode()) / 2**32


def pairs(a):
    t = table(a.triggers, a.strain).merge(pd.read_csv(a.best), on="name")
    t = t[(t.known == (a.signals == "sure")) & ~t.vetoed & (t.n_det > 0)].reset_index(drop=True)
    names = [x.strip() for x in open(a.targets) if x.strip()]
    gps = {}
    for n in names:
        z = np.load(os.path.join(a.samples, n + ".npz"))
        gps[n] = float(np.median(z["geocent_time"]))
    W.update(triggers=t, gps=gps)
    blocks = [names[i :: a.procs * 3] for i in range(a.procs * 3)]
    with mp.get_context("fork").Pool(a.procs) as pool:
        rows = [r for part in pool.imap_unordered(one_target, [b for b in blocks if b]) for r in part]
    r = pd.DataFrame(rows, columns="target name gap_days n_det lnz snr loudness n_eff".split())
    r = r.merge(t[["name", "best", "best_chirp", "mf_snr", "snr"]].rename(columns=dict(snr="listed_snr")), on="name")
    r["match"] = r.lnz - r.best**2 / 2
    r.round(4).to_csv(a.out, index=False)
    print(len(r), "pairs,", r.target.nunique(), "targets,", r.name.nunique(), "signals")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    s = p.add_subparsers(required=True)
    c = s.add_parser("best")
    for name in "strain triggers out".split():
        c.add_argument(name)
    c.set_defaults(run=best)
    c = s.add_parser("pairs")
    for name in "samples strain triggers best targets out".split():
        c.add_argument(name)
    c.add_argument("--window", choices=("far", "near"), required=True), c.add_argument("-k", type=int, default=256)
    c.add_argument("--signals", choices=("half-heard", "sure"), default="half-heard", help="sure: mergers in the main catalog")
    c.add_argument("--keep", type=float, default=1.0, help="use only this share of the pairs (for quick background runs)")
    c.set_defaults(run=pairs)
    for c in s.choices.values():
        c.add_argument("--procs", type=int, default=4)
    a = p.parse_args()
    W["a"] = a
    a.run(a)
