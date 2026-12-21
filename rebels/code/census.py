"""Rebels census: which merging black holes spin 'the wrong way' (chi_eff < 0), and how sure are we?

Inputs
  SAMPLES_DIR  per-event .npz posterior samples (from fetch_samples.py)
  POP_FILE     LVK GWTC-6.0 population result ChiEffMixture_VarCut1.h5 (zenodo.org/records/25102420)
Outputs (OUTDIR)
  census.csv   one row per event
  summary.json headline numbers, incl. the noise-only false-alarm test

Three ways of asking "is this one a rebel?"
  1. As LVK measured it (their default, uninformative spin prior). The prior on chi_eff is
     symmetric around 0, so the posterior odds of chi_eff<0 equal the Bayes factor.
  2. Population-informed: reweight each event to LVK's own GWTC-6 effective-spin population
     (Gaussian + broad component, mass-dependent mixing), p(chi_eff | m1).
  3. A null test: if NO black hole binary truly had chi_eff < 0, how many events would look
     like confident rebels just from measurement noise?
"""
import glob, json, os, sys
import numpy as np, h5py

RNG = np.random.default_rng(20261221)
AMAX = 0.99
BF_CUT = 10.0          # "strong" in Jeffreys' scale: posterior odds 10:1 that chi_eff < 0


# ---------- 1. the PE prior on chi_eff given mass ratio q ----------
def build_pe_prior(nq=60, nx=240, ndraw=4_000_000):
    """p(chi_eff | q) for spin magnitudes U(0, 0.99) and isotropic tilts (LVK default)."""
    qe = np.linspace(0.02, 1.0, nq + 1)
    xe = np.linspace(-1, 1, nx + 1)
    q = RNG.uniform(qe[0], qe[-1], ndraw)
    a1, a2 = RNG.uniform(0, AMAX, (2, ndraw))
    c1, c2 = RNG.uniform(-1, 1, (2, ndraw))
    chi = (a1 * c1 + q * a2 * c2) / (1 + q)
    H, _, _ = np.histogram2d(q, chi, bins=[qe, xe])
    H /= H.sum(1, keepdims=True) * np.diff(xe)[None, :]
    H = np.maximum(H, 1e-6)
    def pdf(qv, xv):
        i = np.clip(np.searchsorted(qe, qv) - 1, 0, nq - 1)
        j = np.clip(np.searchsorted(xe, xv) - 1, 0, nx - 1)
        return H[i, j]
    return pdf


# ---------- 2. LVK's GWTC-6 effective-spin population ----------
def load_population(path, ndraws=400):
    g = h5py.File(path, "r")["posterior/rates_on_grids/p_Xeffm1_tot_2D"]
    m1g, xg = g["positions"][0], g["positions"][1]
    R = g["rates"][()].reshape(-1, len(m1g), len(xg))      # (draw, m1, chi_eff)
    sel = RNG.choice(len(R), min(ndraws, len(R)), replace=False)
    R = R[sel]
    R = R / np.maximum(np.trapezoid(R, xg, axis=2)[:, :, None], 1e-300)  # p(chi_eff | m1)
    return m1g, xg, R


def pop_pdf(m1g, xg, R, m1, chi):
    """p_pop(chi | m1) for every population draw: shape (draw, sample). Nearest m1 row, linear in chi."""
    i = np.clip(np.searchsorted(m1g, m1), 0, len(m1g) - 1)
    j = np.clip(np.searchsorted(xg, chi) - 1, 0, len(xg) - 2)
    t = (chi - xg[j]) / (xg[j + 1] - xg[j])
    return R[:, i, j] * (1 - t) + R[:, i, j + 1] * t


def odds(p, n):
    p = np.clip(p, 0.5 / n, 1 - 0.5 / n)
    return p / (1 - p)


# ---------- 3. per-event census ----------
def analyse(files, pe_prior, pop):
    m1g, xg, R = pop
    rows, gauss = [], []
    for fn in files:
        d = np.load(fn)
        ev = os.path.basename(fn)[:-4]
        chi, q, m1 = d["chi_eff"], d["mass_ratio"], d["mass_1_source"]
        n = len(chi)
        p_neg = np.mean(chi < 0)
        # population-informed probability, one value per population draw
        w = pop_pdf(m1g, xg, R, m1, chi) / pe_prior(q, chi)[None, :]
        w /= w.sum(1, keepdims=True)
        p_pop = (w * (chi < 0)).sum(1)
        neff = 1.0 / (w ** 2).sum(1)
        # Gaussian summary of the chi_eff likelihood (posterior divided by prior), for the null test
        lw = 1.0 / pe_prior(q, chi)
        lw /= lw.sum()
        mu = np.sum(lw * chi)
        sig = np.sqrt(max(np.sum(lw * (chi - mu) ** 2), 1e-6))
        gauss.append((mu, sig, np.median(m1), np.median(q)))
        rows.append(dict(
            event=ev, catalog=str(d["catalog"]), pe_label=str(d["label"]), n_samples=n,
            m1_source=np.median(m1), m2_source=np.median(d["mass_2_source"]), q=np.median(q),
            chi_eff_med=np.median(chi), chi_eff_lo90=np.quantile(chi, 0.05), chi_eff_hi90=np.quantile(chi, 0.95),
            chi_p_med=np.median(d["chi_p"]) if "chi_p" in d else np.nan,
            p_neg=p_neg, bf_neg=odds(p_neg, n), p_lt_m01=np.mean(chi < -0.1),
            p_neg_pop=np.median(p_pop), p_neg_pop_lo=np.quantile(p_pop, 0.05), p_neg_pop_hi=np.quantile(p_pop, 0.95),
            neff_pop=np.median(neff),
            lik_mu=mu, lik_sigma=sig,
            snr=np.median(d["network_matched_filter_snr"]) if "network_matched_filter_snr" in d else np.nan,
        ))
    return rows, np.array(gauss)


# ---------- 4. null test: a universe with no wrong-way spinners ----------
def null_test(gauss, pe_prior, pop, nsim=2000, cuts=(BF_CUT, 3.0)):
    """Draw each event's true chi_eff from LVK's population with the chi_eff<0 part removed,
    add that event's own measurement noise, and count how many would pass each Bayes-factor cut."""
    m1g, xg, R = pop
    xs = np.linspace(-1, 1, 801)
    counts = {c: np.zeros(nsim, int) for c in cuts}
    for k, (mu, sig, m1, q) in enumerate(gauss):
        prior = pe_prior(np.full_like(xs, q), xs)
        dr = RNG.integers(0, len(R), nsim)
        i = np.clip(np.searchsorted(m1g, m1), 0, len(m1g) - 1)
        # true values from the positive-only population (one draw of the population per simulation)
        pos = xg >= 0
        cdfs = np.cumsum(R[:, i, :] * pos[None, :], axis=1)
        cdfs /= cdfs[:, -1:]
        u = RNG.uniform(size=nsim)
        truth = np.array([np.interp(u[s], cdfs[dr[s]], xg) for s in range(nsim)])
        obs = truth + RNG.normal(0, sig, nsim)
        # posterior with the LVK default prior and a Gaussian likelihood centred at obs
        like = np.exp(-0.5 * ((xs[None, :] - obs[:, None]) / sig) ** 2)
        post = like * prior[None, :]
        pneg = post[:, xs < 0].sum(1) / post.sum(1)
        bf = pneg / np.maximum(1 - pneg, 1e-12)
        for c in cuts:
            counts[c] += bf > c
    return counts


def main():
    samples_dir, pop_file, outdir = sys.argv[1:4]
    files = sorted(glob.glob(os.path.join(samples_dir, "*.npz")))
    pe_prior = build_pe_prior()
    pop = load_population(pop_file)
    rows, gauss = analyse(files, pe_prior, pop)
    os.makedirs(outdir, exist_ok=True)
    keys = list(rows[0].keys())
    rows.sort(key=lambda r: -r["p_neg"])
    with open(os.path.join(outdir, "census.csv"), "w") as fh:
        fh.write(",".join(keys) + "\n")
        for r in rows:
            fh.write(",".join(f"{r[k]:.4g}" if isinstance(r[k], float) else str(r[k]) for k in keys) + "\n")
    bbh = [r for r in rows if r["m2_source"] > 3]
    obs = {c: int(sum(r["bf_neg"] > c for r in bbh)) for c in (BF_CUT, 3.0)}
    counts = null_test(gauss[[i for i, f in enumerate(files)
                              if np.median(np.load(f)["mass_2_source"]) > 3]], pe_prior, pop)
    summary = dict(
        n_events=len(rows), n_bbh=len(bbh),
        observed_bf_gt10=obs[BF_CUT], observed_bf_gt3=obs[3.0],
        expected_wrong_way_pop=float(sum(r["p_neg_pop"] for r in bbh)),
        null_bf_gt10_mean=float(counts[BF_CUT].mean()), null_bf_gt10_p95=float(np.quantile(counts[BF_CUT], 0.95)),
        null_p_value_bf10=float(np.mean(counts[BF_CUT] >= obs[BF_CUT])),
        null_bf_gt3_mean=float(counts[3.0].mean()), null_bf_gt3_p95=float(np.quantile(counts[3.0], 0.95)),
        null_p_value_bf3=float(np.mean(counts[3.0] >= obs[3.0])),
    )
    json.dump(summary, open(os.path.join(outdir, "summary.json"), "w"), indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
