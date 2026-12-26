"""Gate 0 recovery test: make fake lensed twins from real O4a posteriors and check the kinship score finds them.

A lensed pair is one binary seen twice through different detector noise, the second image usually
fainter. For each real event A we take one of its posterior samples as the "true" binary theta0 and build
  image 1: A's posterior shape, re-centred at theta0 + noise1   (noise1 ~ A's posterior covariance)
  image 2: A's posterior shape widened by s, re-centred at theta0 + noise2 (noise2 ~ s^2 x covariance)
using two disjoint halves of A's samples, then clip to the physical ranges. s = 1 (equal brightness),
1.5 and 2 (second image 2x fainter in SNR). This is a posterior-level simulation, not a full waveform
injection + PE run; it tests the statistic and thresholds, not the PE pipeline.

usage: python injections.py SAMPLES_DIR events.txt background_pairs.csv OUT.csv [--reps 3]
"""
import argparse, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import overlap as O

LO = np.array([0, 0, 0, 0, -1, -1, -np.inf, -1]); HI = np.array([np.inf, np.inf, .99, .99, 1, 1, np.inf, 1])

def make_image(C, mean, s):
    Y = mean + s * C
    Y = np.clip(Y, LO, HI)
    Y[:, O.RA] = np.mod(Y[:, O.RA], 2 * np.pi)
    return Y

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("samples"); ap.add_argument("events"); ap.add_argument("background"); ap.add_argument("out")
    ap.add_argument("--reps", type=int, default=3)
    a = ap.parse_args()
    bg = pd.read_csv(a.background).log10_overlap.values
    rng = np.random.default_rng(20261221)
    rows = []
    for ev in open(a.events).read().split():
        _, _, X = O.load(os.path.join(a.samples, ev + ".npz"), n=6000, seed=2)
        if len(X) < 2000:
            continue
        h = len(X) // 2
        mu, Cov = X.mean(0), np.cov(X, rowvar=False) + 1e-10 * np.eye(X.shape[1])
        L = np.linalg.cholesky(Cov)
        for rep in range(a.reps):
            theta0 = X[rng.integers(len(X))]
            for s in (1.0, 1.5, 2.0):
                C1 = X[:h] - X[:h].mean(0); C2 = X[h:] - X[h:].mean(0)
                I1 = make_image(C1, theta0 + L @ rng.standard_normal(8), 1.0)
                I2 = make_image(C2, theta0 + s * (L @ rng.standard_normal(8)), s)
                I1, I2 = I1[:3000], I2[:3000]
                v = O.log10_overlap(I1, O.bandwidth(I1), I2, O.bandwidth(I2))
                fpp = (bg >= v).mean()
                rows.append(dict(event=ev, rep=rep, s=s, log10_overlap=v, fpp_vs_real_pairs=fpp))
        print(ev, flush=True)
    df = pd.DataFrame(rows); df.to_csv(a.out, index=False)
    for s, g in df.groupby("s"):
        print(f"s={s}: median log10 overlap {g.log10_overlap.median():.2f}, recovered at FPP<1%: {(g.fpp_vs_real_pairs < 0.01).mean():.0%}, at FPP<10%: {(g.fpp_vs_real_pairs < 0.1).mean():.0%}")
