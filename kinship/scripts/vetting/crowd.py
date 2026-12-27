"""Vetting check 2 (crowd): how often does luck alone make a pair as good as the lead?

Builds mock catalogs that cannot contain a lensed pair and scores all their pairs with the frozen Gate 0 score:
  - every real event keeps its own posterior (its real measurement errors),
  - its detector-frame masses are multiplied by one random factor exp(N(0, h)). h is several times wider than
    the chirp-mass precision, so accidental matches between two events are broken and new ones appear by luck,
    while the overall mass distribution, including the crowd near 8 to 10 solar masses, stays in place,
  - its sky position is rotated by a random angle in right ascension,
  - arrival times are shuffled among the events of the same observing run.
Exact scores are computed for pairs whose fast Gaussian score passes a cut; the cut is checked on the real catalog.

usage: python crowd.py OUT.csv --mocks 200 --seed 1 --cut 1.0 [--h 0.05] DIR [DIR ...]
       --mocks 0 scores the real catalog instead (check of this code against the first pass)
"""

import argparse, csv, glob, json, os, sys, time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np, pandas as pd, numba as nb

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import overlap as O
from time_delay import log10_R
import datetime as dt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "..", "data")
TIER1, LEAD = 2.31, 5.9642


@nb.njit(fastmath=True)
def kernel_sum(A, B):
    """sum over all sample pairs of exp(-q/2); A is (n1, 8), B is (8, n2) so the inner loop vectorises"""
    n2 = B.shape[1]
    q = np.empty(n2, np.float32)
    s = 0.0
    for i in range(A.shape[0]):
        q[:] = 0.0
        for k in range(8):
            a = A[i, k]
            b = B[k]
            for j in range(n2):
                t = a - b[j]
                q[j] += t * t
        for j in range(n2):
            if q[j] < 90.0:
                s += np.exp(-0.5 * q[j])
    return s


def exact(X1, H1, X2, H2):
    """same quantity as overlap.log10_overlap, compiled"""
    S = H1 + H2
    L = np.linalg.cholesky(S)
    Li = np.linalg.inv(L).T
    sig = np.sqrt(S[O.RA, O.RA])
    shifts = [0.0]
    if X1[:, O.RA].min() - X2[:, O.RA].max() + 2 * np.pi < 8 * sig:
        shifts.append(2 * np.pi)
    if X2[:, O.RA].min() - X1[:, O.RA].max() + 2 * np.pi < 8 * sig:
        shifts.append(-2 * np.pi)
    c = X1.mean(0)
    Z1 = ((X1 - c) @ Li).astype(np.float32)
    tot = 0.0
    for sh in shifts:
        Y = X2 - c
        Y[:, O.RA] += sh
        tot += kernel_sum(Z1, np.ascontiguousarray((Y @ Li).astype(np.float32).T))
    if tot <= 0:
        return O.FLOOR
    li = np.log(tot) - 4 * np.log(2 * np.pi) - np.log(np.diag(L)).sum() - np.log(len(X1)) - np.log(len(X2))
    return max((li - O.LOG_PRIOR) / np.log(10), O.FLOOR)


def gauss_all(M, C, I, J):
    """overlap.log10_overlap_gauss for many pairs at once"""
    out = np.empty(len(I))
    for a in range(0, len(I), 20000):
        i, j = I[a : a + 20000], J[a : a + 20000]
        S = C[i] + C[j]
        d = np.einsum("nkk->nk", S)
        d += np.where(d < 1e-8, 1e-4, 0.0)
        Si = np.linalg.inv(S)
        ld = np.linalg.slogdet(S)[1]
        best = np.full(len(i), -np.inf)
        for sh in (-2 * np.pi, 0.0, 2 * np.pi):
            dm = M[i] - M[j]
            dm[:, O.RA] += sh
            best = np.maximum(best, -0.5 * np.einsum("nk,nkl,nl->n", dm, Si, dm))
        out[a : a + 20000] = (best - 4 * np.log(2 * np.pi) - 0.5 * ld - O.LOG_PRIOR) / np.log(10)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("dirs", nargs="+")
    ap.add_argument("--mocks", type=int, default=200)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--cut", type=float, default=1.0)
    ap.add_argument("--h", type=float, default=0.05)
    a = ap.parse_args()
    paths = {}
    for d in a.dirs:
        for p in sorted(glob.glob(os.path.join(d, "GW*.npz"))):
            paths[os.path.basename(p)[:-4]] = p
    names = sorted(paths)
    X0 = [O.load(paths[e], n=3000, seed=1)[2] for e in names]
    run = {r["event"]: r["run"] for r in csv.DictReader(open(os.path.join(DATA, "catalog_files.csv")))}
    runs = np.array([run[e] for e in names])
    fit = json.load(open(os.path.join(DATA, "time_delay_fit.json")))
    t0 = np.array([dt.datetime.strptime(e[2:], "%y%m%d_%H%M%S").timestamp() / 86400 for e in names])
    I, J = np.triu_indices(len(names), 1)
    rng = np.random.default_rng(a.seed)
    rows = []
    for m in range(max(a.mocks, 1)):
        tic = time.time()
        if a.mocks == 0:
            X, t = X0, t0
        else:
            f = np.exp(rng.normal(0, a.h, len(names)))
            al = rng.uniform(0, 2 * np.pi, len(names))
            X = []
            for x, ff, aa in zip(X0, f, al):
                y = x.copy()
                y[:, :2] *= ff
                y[:, O.RA] = np.mod(y[:, O.RA] + aa, 2 * np.pi)
                X.append(y)
            t = t0.copy()
            for r in np.unique(runs):
                s = np.where(runs == r)[0]
                t[s] = t0[rng.permutation(s)]
        R = log10_R(np.abs(t[I] - t[J]), fit)
        g = gauss_all(np.array([x.mean(0) for x in X]), np.array([np.cov(x, rowvar=False) for x in X]), I, J) + R
        H = [O.bandwidth(x) for x in X]
        k = np.where(g > a.cut)[0]
        s = np.array([exact(X[I[q]], H[I[q]], X[J[q]], H[J[q]]) for q in k]) + R[k]
        top = np.argsort(-s)[:3]
        cross = runs[I[k]] != runs[J[k]]
        mc = lambda q: float(np.median((X[q][:, 0] * X[q][:, 1]) ** 0.6 / (X[q][:, 0] + X[q][:, 1]) ** 0.2))
        r = dict(
            mock=m,
            seed=a.seed,
            h=a.h,
            evaluated=len(k),
            best=s[top[0]],
            second=s[top[1]],
            third=s[top[2]],
            best_e1=names[I[k[top[0]]]],
            best_e2=names[J[k[top[0]]]],
            best_mc=mc(I[k[top[0]]]),
            best_cross=bool(cross[top[0]]),
            n_ge_lead=int((s >= LEAD).sum()),
            n_ge_4715=int((s >= 4.715).sum()),
        )
        if a.cut <= 1.5:
            r.update(
                tier1=int((s >= TIER1).sum()),
                tier1_cross=int((cross & (s >= TIER1)).sum()),
                **{
                    "tier1_" + q: int((~cross & (runs[I[k]] == q) & (s >= TIER1)).sum())
                    for q in ("O3a", "O3b", "O4a", "O4b", "O4c")
                }
            )
        rows.append(r)
        if m < 2:
            print(r, round(time.time() - tic, 1), "s", flush=True)
        pd.DataFrame(rows).to_csv(a.out, index=False)
