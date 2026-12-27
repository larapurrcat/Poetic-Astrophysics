"""Is every target recognised in its own recording?

  python own.py SAMPLES_DIR STRAIN_DIR TARGETS.txt OUT.csv

LVK's files give the ln likelihood of every posterior sample. We compute it again with our own waveforms, noise curves
and recordings. The two need not be equal (our noise curves are simpler), but samples that LVK likes more should be
the ones that we like more. If a target's samples are turned into the wrong waveforms, the correlation is near zero.

  lvk, ours     median ln likelihood of the samples, against noise
  correlation   between the two, over the samples
  match         ln evidence for the target in its own recording - (loudest template)^2 / 2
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

import match as M

W = {}


def own(name):
    a = W["a"]
    path = os.path.join(a.samples, name + ".npz")
    z = np.load(path)
    t = M.Target(path, n=a.n, seed=1)
    rec = M.Recording(os.path.join(a.strain, name + ".npz"), float(np.median(z["geocent_time"])))
    m = M.match(t, rec, keep=True)
    ours = (np.exp(m["ln_loudness"][0]) * m["heard"]) ** 2 / 2
    chirp, q = z["chirp_mass"], z["mass_ratio"]
    i = int(np.argmax(z["log_likelihood"]))
    best = max(M.loudest(rec, (float(chirp[i]), float(q[i]), float(z["chi_eff"][i])))[0], m["snr"])
    return name, t.setup[0], "".join(M.DETECTORS[i][0] for i in rec.segment(t.duration)), np.median(t.lnl), np.median(ours), np.corrcoef(ours, t.lnl)[0, 1], m["lnz"] - best**2 / 2


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in "samples strain targets out".split():
        p.add_argument(x)
    p.add_argument("-n", type=int, default=256), p.add_argument("--procs", type=int, default=4)
    W["a"] = a = p.parse_args()
    with mp.get_context("fork").Pool(a.procs) as pool:
        r = pd.DataFrame(pool.map(own, [x.strip() for x in open(a.targets) if x.strip()], chunksize=1), columns="target f_ref detectors lvk ours correlation match".split())
    r.round(2).to_csv(a.out, index=False)
    print(r.round(2).sort_values("correlation").head(12).to_string(index=False))
    print("median correlation", r.correlation.median().round(2), " match 5/50/95%:", np.percentile(r.match, [5, 50, 95]).round(1))
