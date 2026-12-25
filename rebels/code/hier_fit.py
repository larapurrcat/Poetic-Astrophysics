"""Our own population fit: is there a real wrong-way tail, and how big is it?

Model ("narrow peak + broad component", the same shape LVK's ChiEffMixture uses, but
without mass dependence):
    p(chi_eff) = (1 - lam) * Normal(mu, sigma) + lam * Uniform(xmin, xmax),  truncated to [-1, 1]
Compared against the same model forced to have NO negative chi_eff (truncated at 0).
Evidence (Bayes factor) from nested sampling (dynesty).

Caveat: selection effects are not included. Positive chi_eff makes signals slightly louder,
so detected samples over-represent positive spins; ignoring that makes the negative fraction
we infer conservative (too low, not too high).

Usage: python hier_fit.py chi_eff_likelihoods.npz OUTDIR [M1_MIN M1_MAX]
"""
import json, os, sys
import numpy as np
from scipy.stats import norm
import dynesty

d = np.load(sys.argv[1])
outdir = sys.argv[2]
X, L = d["grid"], d["L"]
m1lo, m1hi = (float(sys.argv[3]), float(sys.argv[4])) if len(sys.argv) > 4 else (0, 1e9)
bbh = (d["m2"] > 3) & (d["m1"] >= m1lo) & (d["m1"] < m1hi)
L = L[bbh]
dx = X[1] - X[0]


def pdf(theta, positive_only):
    mu, lsig, lam, xmin, xmax = theta
    sig = 10 ** lsig
    lo = 0.0 if positive_only else -1.0
    g = norm.pdf(X, mu, sig) * (X >= lo)
    g /= max(g.sum() * dx, 1e-300)
    a = max(xmin, lo)
    b = max(xmax, a + 0.05)  # keep the broad component at least 0.05 wide
    u = ((X >= a) & (X <= b)).astype(float)
    u /= max(u.sum() * dx, 1e-300)
    return (1 - lam) * g + lam * u


def make(positive_only):
    def loglike(theta):
        p = pdf(theta, positive_only)
        z = L @ p  # each L row sums to 1, so this is the expectation of p under the likelihood
        return float(np.sum(np.log(np.maximum(z, 1e-300))))

    def prior(u):
        return np.array([-0.3 + 0.6 * u[0],          # mu
                         -2.0 + 2.0 * u[1],          # log10 sigma in [0.01, 1]
                         u[2],                       # broad-component fraction
                         -1.0 + 1.0 * u[3],          # xmin in [-1, 0]
                         0.0 + 1.0 * u[4]])          # xmax in [0, 1]
    return loglike, prior


res = {}
for name, pos in [("with_wrong_way", False), ("no_wrong_way", True)]:
    ll, pt = make(pos)
    s = dynesty.NestedSampler(ll, pt, 5, nlive=500, sample="rwalk", bootstrap=0,
                              rstate=np.random.default_rng(7))
    s.run_nested(dlogz=0.1, print_progress=False)
    r = s.results
    w = np.exp(r.logwt - r.logz[-1])
    samp = dynesty.utils.resample_equal(r.samples, w / w.sum(), rstate=np.random.default_rng(1))
    fneg = np.array([np.sum(pdf(t, pos)[X < 0]) * dx for t in samp[::5]])
    flt01 = np.array([np.sum(pdf(t, pos)[X < -0.1]) * dx for t in samp[::5]])
    res[name] = dict(logz=float(r.logz[-1]), logz_err=float(r.logzerr[-1]),
                     median=dict(zip(["mu", "log10_sigma", "lam", "xmin", "xmax"], np.median(samp, 0).round(3).tolist())),
                     xmin_90=np.quantile(samp[:, 3], [0.05, 0.5, 0.95]).round(3).tolist(),
                     frac_neg_90=np.quantile(fneg, [0.05, 0.5, 0.95]).round(3).tolist(),
                     frac_lt_m01_90=np.quantile(flt01, [0.05, 0.5, 0.95]).round(3).tolist())
    np.save(os.path.join(outdir, f"hier_samples_{name}.npy"), samp)
res["ln_bayes_factor_wrong_way_tail"] = res["with_wrong_way"]["logz"] - res["no_wrong_way"]["logz"]
res["n_bbh"] = int(bbh.sum())
res["m1_range"] = [m1lo, m1hi]
json.dump(res, open(os.path.join(outdir, "hier_fit.json"), "w"), indent=1)
print(json.dumps(res, indent=1))
