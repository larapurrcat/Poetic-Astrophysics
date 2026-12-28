"""Selection-aware, mass-dependent fit: do wrong-way spinners concentrate at 12-20 solar masses?

Physical model for each binary's effective spin, given the heavier mass m1 and mass ratio q:
    p(chi | m1, q) = (1 - f(m1)) * Aligned(chi)  +  f(m1) * Random(chi | q)
  Aligned: a Gaussian(mu, sigma) restricted to chi >= 0 (pairs born together, spins roughly
           along the orbit: they never go wrong-way in this model)
  Random:  spins pointing in random directions, magnitudes uniform up to 0.99 (pairs that met
           later, e.g. in star clusters). Symmetric, so half of these spin wrong-way.
So every wrong-way spinner must come from the Random group, and f(m1) is the fraction of
"cluster-like" binaries at that mass.

Models compared (Bayesian evidence, nested sampling):
  M0  f = 0 everywhere            (no wrong-way spinners at all)
  M1  one f for all masses
  M2  f_B in 12-20 Msun, f_rest elsewhere   (the 12-20 hypothesis)
  M4  a separate f in each of the 4 LVK windows (A <12, B 12-20, C 20-45, D >45)

Selection effects: LVK's cumulative O1-O4c injection campaign (zenodo 22286569). Detection =
FAR < 0.25 per year in any search (O3, O4) or semianalytic SNR of 11 or more (O1, O2), as in the GWTC-6.0
population paper. (Until 27 December 2026 this script used 1 per year and 10, the cuts of older papers.)
Within each mass window the detectable fraction alpha_w(Lambda) is estimated by reweighting found
injections to a fixed fiducial mass/redshift population and to the trial spin model; the
likelihood of the N_w events in window w is prod_i Z_i / alpha_w^N_w.

Usage: python sel_fit.py chi_eff_likelihoods.npz INJECTIONS.hdf OUTDIR
Settings (environment variables): MODELS=M4fold,M4g picks the models, FID_ALPHA=2.5 the assumed mass slope,
WITHOUT=GW241110 leaves events out, SEED=1 the random numbers of the sampler.
"""
import json, os, sys
import numpy as np, h5py
from scipy.stats import norm
import dynesty

sys.path.insert(0, os.path.dirname(__file__))
from census import build_pe_prior

FAR_CUT, SNR_CUT = 0.25, 11.0        # per year; signal-to-noise ratio
WITHOUT = [x for x in os.environ.get("WITHOUT", "").split(",") if x]
WINDOWS = [(0, 12), (12, 20), (20, 45), (45, 1e9)]
NAMES = ["A_lt12", "B_12_20", "C_20_45", "D_gt45"]
pe_prior = build_pe_prior()          # p(chi | q) for random spins, |a| < 0.99


def load_events(path):
    d = np.load(path)
    keep = (d["m2"] > 3) & ~np.array([any(str(e).startswith(x) for x in WITHOUT) for e in d["events"]])
    X = d["grid"]
    L, m1, q = d["L"][keep], d["m1"][keep], d["q"][keep]
    rnd = np.array([pe_prior(np.full_like(X, qq), X) for qq in q])   # Random(chi | q_i) on grid
    w = np.digitize(m1, [b for _, b in WINDOWS[:-1]])
    return X, L, rnd, w, d["events"][keep]


def load_injections(path):
    with h5py.File(path, "r") as f:
        e = f["events"]
        ngen = f.attrs["total_generated"]
        searches = [s.decode() if isinstance(s, bytes) else s for s in f.attrs["searches"]]
        names = e.dtype.names
        cols = ["mass1_source", "mass2_source", "redshift", "spin1_magnitude", "spin1_polar_angle",
                "spin2_magnitude", "spin2_polar_angle", "semianalytic_observed_phase_maximized_snr_net", "weights",
                "lnpdraw_mass1_source_mass2_source_redshift_spin1_magnitude_spin1_polar_angle_spin1_azimuthal_angle_spin2_magnitude_spin2_polar_angle_spin2_azimuthal_angle"]
        far_cols = [c for c in names if c.endswith("_far")]
        data = {c: e[c] for c in cols + far_cols}
    far = np.min([data[c] for c in far_cols], axis=0)
    found = (far < FAR_CUT) | (data["semianalytic_observed_phase_maximized_snr_net"] >= SNR_CUT)
    m1, m2, z = data["mass1_source"][found], data["mass2_source"][found], data["redshift"][found]
    a1, a2 = data["spin1_magnitude"][found], data["spin2_magnitude"][found]
    t1, t2 = data["spin1_polar_angle"][found], data["spin2_polar_angle"][found]
    lnpdraw = data[cols[-1]][found]
    wts = data["weights"][found]
    q = m2 / m1
    chi = (a1 * np.cos(t1) + q * a2 * np.cos(t2)) / (1 + q)
    # reference population: fiducial masses/redshift x random spins (a ~ U(0,1), isotropic)
    ln_ref = (fiducial_mass_z(m1, q, z)
              + np.log(np.sin(t1) / 2) + np.log(np.sin(t2) / 2) - 2 * np.log(2 * np.pi))
    lw = ln_ref - lnpdraw
    keep = (m2 > 3) & np.isfinite(lw) & (a1 < 0.99) & (a2 < 0.99)
    w = wts[keep] * np.exp(lw[keep] - lw[keep].max())
    ess = w.sum() ** 2 / (w ** 2).sum()
    chi_k, q_k, m1_k = chi[keep], q[keep], m1[keep]
    return dict(chi=chi_k, q=q_k, m1=m1_k, w=w / w.max(), ess_before=float(ess),
                win=np.digitize(m1_k, [b for _, b in WINDOWS[:-1]]),
                ref=pe_prior(q_k, chi_k), n_found=int(found.sum()), ngen=int(ngen))


def fiducial_mass_z(m1, q, z):
    """log density (unnormalised) of a fiducial BBH population: power law + Gaussian peak in m1,
    q^1.1, merger rate tracking (1+z)^2.7 per comoving volume. Close to LVK's GWTC-4/5 fits."""
    alpha = float(os.environ.get("FID_ALPHA", "3.5"))   # robustness: vary the fiducial mass slope
    pl = m1 ** -alpha * (m1 > 5) * (m1 < 150)
    pk = np.exp(-0.5 * ((m1 - 34) / 3.5) ** 2) / 3.5
    p_m1 = 0.97 * pl / np.sum(np.arange(5, 150, 0.1) ** -alpha * 0.1) + 0.03 * pk / 2.5066
    from astropy.cosmology import Planck15
    dvdz = Planck15.differential_comoving_volume(z).value * 4 * np.pi
    p_z = dvdz * (1 + z) ** 1.7
    # injections are drawn in (m1, m2); convert q^1.1 to density in m2: p(m2|m1) = p(q)/m1
    return np.log(p_m1 + 1e-300) + 1.1 * np.log(q) - np.log(m1) + np.log(p_z + 1e-300)


def aligned(X, mu, sig):
    g = norm.pdf(X, mu, sig) * (X >= 0)
    dx = X[1] - X[0]
    return g / max(g.sum() * dx, 1e-300)


def aligned_at(x, mu, sig):
    lo = norm.cdf(0, mu, sig)
    return norm.pdf(x, mu, sig) * (x >= 0) / max(1 - lo, 1e-300)


def make_loglike(model, X, L, rnd, w_ev, inj):
    dx = X[1] - X[0]
    n_w = np.array([(w_ev == k).sum() for k in range(4)])
    # bin the found injections on the chi grid once: S[k, b] = sum over window-k injections in bin b
    # of 1/ref. Then the aligned part of alpha_k is a dot product with the aligned pdf on the grid.
    edges = np.r_[X - dx / 2, X[-1] + dx / 2]
    S = np.array([np.histogram(inj["chi"][inj["win"] == k], bins=edges,
                               weights=inj["w"][inj["win"] == k] / inj["ref"][inj["win"] == k])[0]
                  for k in range(4)])
    N = np.array([inj["w"][inj["win"] == k].sum() for k in range(4)])
    Npos = np.array([inj["w"][(inj["win"] == k) & (inj["chi"] >= 0)].sum() for k in range(4)])
    # which windows let the random-spin group spin wrong-way (symmetric) vs only "forward" (folded)
    sym = np.array(SYMMETRIC.get(model, [True] * 4))
    rnd_fold = 2 * rnd * (X >= 0)[None, :]
    zr_sym, zr_fold = np.sum(L * rnd, axis=1), np.sum(L * rnd_fold, axis=1)
    zr_all = np.where(sym[w_ev], zr_sym, zr_fold)
    n_rand = np.where(sym, N, 2 * Npos)
    # pieces for the "lean" model M4g: random group with a fraction g spinning wrong-way
    z_pos = np.sum(L * rnd * (X >= 0)[None, :], axis=1)
    z_neg = np.sum(L * rnd * (X < 0)[None, :], axis=1)
    Nneg = N - Npos

    def fvec(theta):
        if model == "M0": return np.zeros(4)
        if model == "M1": return np.full(4, theta[2])
        if model.startswith("M4"): return np.array(theta[2:6])
        if model == "M2": return np.array([theta[3], theta[2], theta[3], theta[3]])
        return np.array(theta[2:6])

    def ll(theta):
        mu, sig = theta[0], 10 ** theta[1]
        f = fvec(theta)
        al = aligned(X, mu, sig)
        # events: integral of likelihood x population; L rows and pdfs live on the same grid
        za = L @ al                       # aligned part (same for all events)
        if model == "M4g":
            # g per window: A and C share one (few rebels there), B and D get their own
            g = np.array([theta[8], theta[6], theta[8], theta[7]])
            zr = 2 * ((1 - g[w_ev]) * z_pos + g[w_ev] * z_neg)
            n_r = 2 * ((1 - g) * Npos + g * Nneg)
        else:
            zr, n_r = zr_all, n_rand
        fe = f[w_ev]
        z = (1 - fe) * za + fe * zr
        out = np.sum(np.log(np.maximum(z, 1e-300)))
        # selection: detectable fraction per window, reweighted from the random-spin reference
        a = (1 - f) * (S @ al) + f * n_r
        out -= float(np.sum(n_w * np.log(np.maximum(a, 1e-300))))
        return float(out)
    return ll


def prior_transform(model):
    def pt(u):
        th = [-0.3 + 0.6 * u[0], -2.0 + 2.0 * u[1]]
        th += list(u[2:])
        if model == "M4g":
            th[6:9] = [0.5 * x for x in th[6:9]]   # g in [0, 0.5]: 0.5 = fully random, 0 = never wrong-way
        return np.array(th)
    return pt


NDIM = {"M4g": 9, "M0": 2, "M1": 3, "M2": 4, "M4": 6, "M4fold": 6, "M4symB": 6, "M4symBD": 6, "M4symD": 6}
# M4 variants: True = random-spin group symmetric (half wrong-way); False = folded to chi >= 0
# (a broad group that never spins wrong-way). Windows A, B, C, D.
SYMMETRIC = {"M4fold": [False] * 4, "M4symB": [False, True, False, False],
             "M4symBD": [False, True, False, True], "M4symD": [False, False, False, True]}


def main():
    ev_file, inj_file, outdir = sys.argv[1:4]
    os.makedirs(outdir, exist_ok=True)
    X, L, rnd, w_ev, names = load_events(ev_file)
    inj = load_injections(inj_file)
    print("events per window", [int((w_ev == k).sum()) for k in range(4)],
          "found injections", inj["n_found"], "used", len(inj["chi"]),
          "ESS", inj["ess_before"],
          "per window", [int((inj["win"] == k).sum()) for k in range(4)], flush=True)
    res = {}
    models = os.environ.get("MODELS", "M0,M1,M2,M4").split(",")
    for model in models:
        ll = make_loglike(model, X, L, rnd, w_ev, inj)
        s = dynesty.NestedSampler(ll, prior_transform(model), NDIM[model], nlive=500, sample="rwalk",
                                  bootstrap=0, rstate=np.random.default_rng(int(os.environ.get("SEED", "11"))))
        s.run_nested(dlogz=0.1, print_progress=False)
        r = s.results
        wt = np.exp(r.logwt - r.logz[-1])
        samp = dynesty.utils.resample_equal(r.samples, wt / wt.sum(), rstate=np.random.default_rng(2))
        np.save(os.path.join(outdir, f"sel_{model}{'_without_' + '_'.join(WITHOUT) if WITHOUT else ''}.npy"), samp)
        q = lambda a: np.quantile(a, [0.05, 0.5, 0.95]).round(3).tolist()
        entry = dict(logz=float(r.logz[-1]), logz_err=float(r.logzerr[-1]),
                     mu=q(samp[:, 0]), log10_sigma=q(samp[:, 1]))
        if model == "M1": entry["f_all"] = q(samp[:, 2])
        if model == "M2": entry.update(f_B=q(samp[:, 2]), f_rest=q(samp[:, 3]),
                                       p_fB_gt_frest=float(np.mean(samp[:, 2] > samp[:, 3])))
        if model.startswith("M4"): entry.update({f"f_{n}": q(samp[:, 2 + k]) for k, n in enumerate(NAMES)})
        if model == "M4g":
            entry.update(g_B=q(samp[:, 6]), g_D=q(samp[:, 7]), g_AC=q(samp[:, 8]),
                         wrongway_frac_B=q(samp[:, 3] * samp[:, 6]), wrongway_frac_D=q(samp[:, 5] * samp[:, 7]),
                         p_gB_lt_0p05=float(np.mean(samp[:, 6] < 0.05)), p_gD_lt_0p05=float(np.mean(samp[:, 7] < 0.05)))
        res[model] = entry
        print(model, json.dumps(entry), flush=True)
    for a, b in [("M1", "M0"), ("M2", "M1"), ("M4", "M1"), ("M2", "M0")]:
        if a in res and b in res:
            res[f"lnBF_{a}_vs_{b}"] = res[a]["logz"] - res[b]["logz"]
    tag = "_".join(models) + "".join("_" + k + v for k, v in (("alpha", os.environ.get("FID_ALPHA")), ("without_", "_".join(WITHOUT))) if v)
    json.dump(res, open(os.path.join(outdir, f"sel_fit_{tag}.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k.startswith("lnBF")}, indent=1))


if __name__ == "__main__":
    main()
