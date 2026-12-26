"""Compute the kinship (posterior overlap) score for every pair of events in a samples folder.

usage: python pair_scores.py OUT.csv DIR [DIR ...] [--events list.txt] [--n 2000] [--procs 4]
A pair is skipped (floor value) when the detector-frame chirp masses clearly disagree.
"""
import argparse, glob, itertools, json, os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import multiprocessing as mp
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import overlap as O

EV = {}
COLS = ["event1", "event2", "log10_overlap", "log10_mc_quick", "log10_gauss"]
GAUSS_CUT = -10.0  # pairs whose Gaussian-approx overlap is below this skip the exact KDE (checked on O4a)

def init(paths, n):
    for p in paths:
        meta, cols, X = O.load(p, n=n, seed=1)
        mc = cols["chirp_mass"] if "chirp_mass" in cols else (cols["mass_1"] * cols["mass_2"]) ** 0.6 / (cols["mass_1"] + cols["mass_2"]) ** 0.2
        EV[meta["event"]] = (X, O.bandwidth(X), mc[:n], meta)

def score(pair):
    a, b = pair
    Xa, Ha, mca, _ = EV[a]; Xb, Hb, mcb, _ = EV[b]
    quick = O.log10_overlap_1d(mca, mcb)
    if quick < -12:
        return a, b, O.FLOOR, quick, np.nan
    g = O.log10_overlap_gauss(Xa, Xb)
    if g < GAUSS_CUT:  # hopeless pair: keep the cheap Gaussian estimate, floored
        return a, b, max(g, O.FLOOR), quick, g
    return a, b, O.log10_overlap(Xa, Ha, Xb, Hb), quick, g

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("out"); ap.add_argument("dirs", nargs="+")
    ap.add_argument("--events"); ap.add_argument("--n", type=int, default=3000); ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--only-with", help="file of events: score only pairs that involve one of them (incremental runs)")
    a = ap.parse_args()
    paths = {}
    for d in a.dirs:  # later folders override earlier ones
        for p in sorted(glob.glob(os.path.join(d, "GW*.npz"))):
            paths[os.path.basename(p)[:-4]] = p
    if a.events:
        keep = set(open(a.events).read().split()); paths = {k: v for k, v in paths.items() if k in keep}
    names = sorted(paths)
    pairs = list(itertools.combinations(names, 2))
    if a.only_with:
        new = set(open(a.only_with).read().split()); pairs = [p for p in pairs if p[0] in new or p[1] in new]
    print(len(names), "events,", len(pairs), "pairs", flush=True)
    with mp.Pool(a.procs, initializer=init, initargs=([paths[k] for k in names], a.n)) as pool:
        rows = []
        for i, r in enumerate(pool.imap_unordered(score, pairs, chunksize=20)):
            rows.append(r)
            if (i + 1) % 2000 == 0:
                print(i + 1, flush=True)
                pd.DataFrame(rows, columns=COLS).to_csv(a.out + ".partial", index=False)
    df = pd.DataFrame(rows, columns=COLS)
    df.sort_values("log10_overlap", ascending=False).to_csv(a.out, index=False)
    print("wrote", a.out)
