"""Posterior-overlap ("kinship") statistic between two gravitational-wave events.

For a strongly lensed pair, both images come from the same binary, so the detector-frame masses, spins
and sky position must agree (distance, arrival time and phase may differ). Following the LVK posterior
overlap test (Haris et al. 2018, arXiv:1807.07062; used in LVK O3/O4a lensing searches), we compute

    B_overlap = integral  p1(theta) p2(theta) / pi(theta)  dtheta

with theta = (m1_det, m2_det, a1, a2, cos tilt1, cos tilt2, ra, sin dec). p1, p2 are Gaussian KDEs of the
two posteriors and pi is the (shared) PE prior, which is uniform in all eight coordinates
(uniform detector-frame component masses, uniform spin magnitude, isotropic spin and sky). For Gaussian
KDEs the integral is exact up to the slowly-varying prior:
    (1/N1N2) sum_jk  Normal(x1_j - x2_k ; 0, H1 + H2) / pi
Right ascension is periodic, so each kernel is summed over ra shifts of -2pi, 0, +2pi.
"""
import json
import numpy as np

PARAMS = ["mass_1", "mass_2", "a_1", "a_2", "cos_tilt_1", "cos_tilt_2", "ra", "sin_dec"]
RA = PARAMS.index("ra")
# Prior box (common to all events): m1, m2 in [1, 400] Msun with m2 <= m1 (area 400^2/2 ~ 8e4),
# a in [0, 0.99], cos tilt in [-1, 1], ra in [0, 2pi], sin dec in [-1, 1].
LOG_PRIOR = -(np.log(399.0 ** 2 / 2) + 2 * np.log(0.99) + 2 * np.log(2) + np.log(2 * np.pi) + np.log(2))
FLOOR = -30.0  # log10 floor, same convention as the LVK O4a release

def load(path, n=2000, seed=0):
    z = np.load(path, allow_pickle=False)
    if "meta" in z.files:  # files written by fetch_table.py
        meta = json.loads(str(z["meta"]))
    else:  # files shared by the Rebels thread (shared-gw-samples/population)
        meta = dict(event=path.rsplit("/", 1)[-1][:-4], pe_label=str(z["label"]), catalog=str(z["catalog"]))
    cols = {k: z[k].astype(np.float64) for k in z.files if z[k].dtype.kind in "fi" and z[k].ndim == 1 and len(z[k]) > 1}
    if "cos_tilt_1" not in cols and "tilt_1" in cols:
        cols["cos_tilt_1"], cols["cos_tilt_2"] = np.cos(cols["tilt_1"]), np.cos(cols["tilt_2"])
    for k in ("a_1", "a_2", "cos_tilt_1", "cos_tilt_2"):  # aligned/non-spinning runs
        if k not in cols:
            cols[k] = np.zeros_like(cols["mass_1"]) if k.startswith("a") else np.ones_like(cols["mass_1"])
    cols["sin_dec"] = np.sin(cols["dec"])
    X = np.column_stack([cols[p] for p in PARAMS])
    rng = np.random.default_rng(seed)
    if len(X) > n:
        X = X[rng.choice(len(X), n, replace=False)]
    return meta, cols, X

BW_SCALE = 0.08  # fixed in Gate 0 (calibrated on O4a against LVK's published values, then frozen)

def bandwidth(X, scale=BW_SCALE):
    """Scott's-rule full-covariance bandwidth (as scipy.stats.gaussian_kde), times a fixed scale.
    Scott's rule over-smooths sharply peaked GW posteriors; scale=0.08 reproduces LVK's O4a values best."""
    n, d = X.shape
    C = np.cov(X, rowvar=False)
    # spin-free runs give zero variance; give them a tiny width so the matrix stays invertible
    C += np.diag(np.where(np.diag(C) < 1e-8, 1e-4, 0.0))
    return scale * C * n ** (-2.0 / (d + 4))

def log10_overlap(X1, H1, X2, H2, chunk=400):
    S = H1 + H2
    L = np.linalg.cholesky(S)
    Linv = np.linalg.inv(L)
    d = X1.shape[1]
    lognorm = -0.5 * d * np.log(2 * np.pi) - np.log(np.diag(L)).sum()
    tot = []
    # a shifted copy only matters if some sample pair is within ~8 sigma of each other across the 0/2pi seam
    sig = np.sqrt(S[RA, RA]); shifts = [0.0]
    if X1[:, RA].min() - X2[:, RA].max() + 2 * np.pi < 8 * sig: shifts.append(2 * np.pi)
    if X2[:, RA].min() - X1[:, RA].max() + 2 * np.pi < 8 * sig: shifts.append(-2 * np.pi)
    for shift in shifts:
        Y2 = X2.copy(); Y2[:, RA] += shift
        Z2 = Y2 @ Linv.T
        for i in range(0, len(X1), chunk):
            Z1 = X1[i:i + chunk] @ Linv.T
            q = (Z1 ** 2).sum(1)[:, None] + (Z2 ** 2).sum(1)[None, :] - 2 * Z1 @ Z2.T
            tot.append(np.logaddexp.reduce(-0.5 * q, axis=None))
    logint = np.logaddexp.reduce(tot) + lognorm - np.log(len(X1)) - np.log(len(X2))
    return max((logint - LOG_PRIOR) / np.log(10), FLOOR)

def log10_overlap_1d(a, b):
    """Quick 1-D overlap on detector chirp mass, used to skip hopeless pairs."""
    ha = np.var(a) * len(a) ** (-0.4); hb = np.var(b) * len(b) ** (-0.4)
    s = np.var(a) + np.var(b) + ha + hb
    dm = np.mean(a) - np.mean(b)
    return (-0.5 * dm ** 2 / s - 0.5 * np.log(2 * np.pi * s)) / np.log(10)

def log10_overlap_gauss(X1, X2):
    """Fast Gaussian approximation of the overlap (each posterior replaced by a Gaussian with its mean and
    covariance; ra wrap handled by taking the best of the three shifts). Used only as a pre-screen."""
    m1, m2 = X1.mean(0), X2.mean(0)
    S = np.cov(X1, rowvar=False) + np.cov(X2, rowvar=False)
    S += np.diag(np.where(np.diag(S) < 1e-8, 1e-4, 0.0))
    Si = np.linalg.inv(S); _, logdet = np.linalg.slogdet(S)
    best = -np.inf
    for shift in (-2 * np.pi, 0.0, 2 * np.pi):
        dm = m1 - m2; dm[RA] += shift
        best = max(best, -0.5 * dm @ Si @ dm)
    logint = best - 0.5 * len(m1) * np.log(2 * np.pi) - 0.5 * logdet
    return (logint - LOG_PRIOR) / np.log(10)
