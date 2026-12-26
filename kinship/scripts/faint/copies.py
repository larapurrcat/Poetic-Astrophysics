"""Plant faint second copies in real detector noise and see how well the matcher recognises them.

  python copies.py SAMPLES_DIR STRAIN_DIR TRIGGERS.csv TARGETS.txt OUT.csv [-n 32]

Each planted copy takes one posterior sample of the target, a random moment of the same observing run (40 s before a
listed signal, so the noise is real), a random loudness between 6 and 12 and a turn of 0 or a quarter cycle. The columns:
  lnz    ln evidence for a copy of this target against noise
  best   signal-to-noise of the best template of any kind (what a normal search would report)
  match  lnz - best^2 / 2: near zero means that the target explains the signal as well as any template could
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


def plant(target, rec, row, z, loudness, turn, rng):
    """Add one copy (posterior sample `row` of the target) to the recording's cached segment.

    Returns its loudness ratio and its template (chirp mass, mass ratio, spin), where the search for the best template starts.
    """
    sample = {k: float(z[k][row]) for k in M.NAMES}
    h = np.array(M.precessing(sample, target.duration, target.spin_taylor))
    f, tau = M._antennas(*(np.array([sample[k]]) for k in ("ra", "dec", "psi")), M.gmst_of(rec.at), M.RESPONSE, M.LOCATION)
    data, signal, power = rec.segment(target.duration), {}, 0.0
    late = rng.uniform(-0.02, 0.02)
    for i, (_, w) in data.items():
        signal[i] = (f[0, i, 0] * h[0] + f[0, i, 1] * h[1]) * np.exp(-2j * np.pi * target.f * (tau[0, i] + late)) * turn
        power += np.sum(w * np.abs(signal[i]) ** 2)
    a = loudness / np.sqrt(power)
    for i, (d, w) in data.items():
        data[i] = ((d + a * signal[i] * w).astype(np.complex64), w)
    m1, m2 = sample["mass_1"], sample["mass_2"]
    return a, ((m1 * m2) ** 0.6 / (m1 + m2) ** 0.2, min(m1, m2) / max(m1, m2), float(z["chi_eff"][row]))


def same_run(windows, when):
    """The listed signals of the observing run that `when` belongs to."""
    runs = windows.groupby("run").gps.agg(["min", "max"])
    return windows[windows.run.isin([r for r, v in runs.iterrows() if v["min"] - 1e6 < when < v["max"] + 1e6])]


def one_target(job):
    name, n = job
    path = os.path.join(W["a"].samples, name + ".npz")
    z = dict(np.load(path))
    rng = np.random.default_rng([77, *name.encode()])
    t = M.Target.cached(path, 4 * W["a"].k, os.path.join(W["a"].strain, "targets"))
    out, windows = [], same_run(W["windows"], float(np.median(z["geocent_time"])))
    while len(out) < n:
        w = windows.iloc[rng.integers(len(windows))]
        rec = M.Recording(os.path.join(W["a"].strain, w["name"] + ".npz"), w.gps - rng.uniform(36, 48))
        if len(rec.segment(t.duration)) < 1:
            continue
        after, quarter = bool(rng.integers(2)), int(rng.integers(2))
        row, loudness = int(rng.integers(len(z["mass_1"]))), rng.uniform(6, 12)
        quiet = M.match(t, rec, after)
        a, start = plant(t, rec, row, z, loudness, (1j if after else -1j) ** quarter, rng)
        r = M.match(t, rec, after)
        best, chirp, _, _ = M.loudest(rec, start)
        out.append((name, w["name"], len(rec.dets), after, quarter, loudness, a, quiet["lnz"], r["lnz"], r["snr"], r["loudness"], r["n_eff"], best, chirp / start[0]))
    return out


COLUMNS = "target window n_det after quarter planted_snr planted_loudness lnz_before lnz snr loudness n_eff best chirp_ratio".split()

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in "samples strain triggers targets out".split():
        p.add_argument(name)
    p.add_argument("-n", type=int, default=32), p.add_argument("-k", type=int, default=256), p.add_argument("--procs", type=int, default=4)
    a = p.parse_args()
    t = pd.concat([pd.read_csv(x) for x in a.triggers.split(",")])
    have = {x[:-4] for x in os.listdir(a.strain) if x.endswith(".npz") and ".tmp" not in x}
    W.update(a=a, windows=t[~t.known & t.name.isin(have)])
    names = [x.strip() for x in open(a.targets) if x.strip()]
    with mp.get_context("fork").Pool(a.procs) as pool:
        rows = [r for part in pool.imap_unordered(one_target, [(x, a.n) for x in names]) for r in part]
    r = pd.DataFrame(rows, columns=COLUMNS)
    r["match"] = r.lnz - r.best**2 / 2
    r.round(4).to_csv(a.out, index=False)
    loud = r[(r.best > 7.5) & (r.best < 10)]
    print(len(r), "copies; for those with best between 7.5 and 10, match 5/25/50/75/95%:", np.percentile(loud.match, [5, 25, 50, 75, 95]).round(1))
