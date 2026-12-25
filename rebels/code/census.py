"""Rebels census: which merging black holes spin 'the wrong way' (chi_eff < 0), and how sure are we?

Inputs
  SAMPLES_DIR  per-event .npz posterior samples (from fetch_samples.py)
  POP_FILE     LVK GWTC-6.0 population result ChiEffMixture_VarCut1.h5 (zenodo.org/records/25102420)
  PDET_FILE    (optional) relative detectability vs chi_eff per mass window, from pdet_chi.py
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


XS = np.linspace(-1, 1, 801)
LNR = []  # per-event, per-population-draw log evidence ratios (full vs no-negative population)


def grid_likelihood(chi, q, pe_prior, bw=0.02):
    """Marginal chi_eff likelihood on XS: smoothed posterior histogram divided by the
    prior averaged over this event's mass-ratio samples. Returns (L, mean, sd)."""
    dx = XS[1] - XS[0]
    h, _ = np.histogram(chi, bins=np.r_[XS - dx / 2, XS[-1] + dx / 2], density=True)
    k = np.exp(-0.5 * (np.arange(-40, 41) * dx / bw) ** 2)
    h = np.convolve(h, k / k.sum(), mode="same")
    qs = RNG.choice(q, min(len(q), 400), replace=False)
    prior = np.mean([pe_prior(np.full_like(XS, qq), XS) for qq in qs], axis=0)
    L = np.where(h > 1e-3 * h.max(), h / prior, 0.0)
    L /= L.sum()
    mu = np.sum(L * XS)
    return L, mu, np.sqrt(np.sum(L * (XS - mu) ** 2))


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
        # the chi_eff likelihood on a grid (posterior density / prior density), for the null test
        L, mu, sig = grid_likelihood(chi, q, pe_prior)
        gauss.append((L, mu, sig, np.median(m1), np.median(q)))
        # how much does this event "need" wrong-way spins? evidence ratio between LVK's population
        # and the same population with every chi_eff < 0 removed (per population draw)
        i1 = np.clip(np.searchsorted(m1g, np.median(m1)), 0, len(m1g) - 1)
        Lg = np.interp(xg, XS, L)
        pf = R[:, i1, :]
        pt = pf * (xg >= 0)[None, :]
        pt = pt / np.trapezoid(pt, xg, axis=1)[:, None]
        zf, zt = np.trapezoid(pf * Lg, xg, axis=1), np.trapezoid(pt * Lg, xg, axis=1)
        lnr = np.log(np.maximum(zf, 1e-300)) - np.log(np.maximum(zt, 1e-300))
        LNR.append(lnr)
        rows.append(dict(
            event=ev, catalog=str(d["catalog"]), pe_label=str(d["label"]), n_samples=n,
            m1_source=np.median(m1), m2_source=np.median(d["mass_2_source"]), q=np.median(q),
            chi_eff_med=np.median(chi), chi_eff_lo90=np.quantile(chi, 0.05), chi_eff_hi90=np.quantile(chi, 0.95),
            chi_p_med=np.median(d["chi_p"]) if "chi_p" in d else np.nan,
            p_neg=p_neg, bf_neg=odds(p_neg, n), p_lt_m01=np.mean(chi < -0.1),
            p_neg_pop=np.median(p_pop), p_neg_pop_lo=np.quantile(p_pop, 0.05), p_neg_pop_hi=np.quantile(p_pop, 0.95),
            neff_pop=np.median(neff), ln_need_neg=float(np.median(lnr)),
            lik_mu=mu, lik_sigma=sig, p_neg_grid=float((L * pe_prior(np.full_like(XS, np.median(q)), XS))[XS < 0].sum() / (L * pe_prior(np.full_like(XS, np.median(q)), XS)).sum()),
            snr=np.median(d["network_matched_filter_snr"]) if "network_matched_filter_snr" in d else np.nan,
        ))
    return rows, gauss


# ---------- 4. null test: a universe with no wrong-way spinners ----------
CRITERIA = {
    "bf_gt10": lambda pn, pm: pn / np.maximum(1 - pn, 1e-12) > 10,
    "bf_gt100": lambda pn, pm: pn / np.maximum(1 - pn, 1e-12) > 100,
    "bf_gt30": lambda pn, pm: pn / np.maximum(1 - pn, 1e-12) > 30,
    "bf_gt3": lambda pn, pm: pn / np.maximum(1 - pn, 1e-12) > 3,
    "p_lt_m01_gt50": lambda pn, pm: pm > 0.5,
    "p_lt_m01_gt75": lambda pn, pm: pm > 0.75,
    "bf_gt10_and_p_lt_m01_gt50": lambda pn, pm: (pn / np.maximum(1 - pn, 1e-12) > 10) & (pm > 0.5),
}


PDET = None  # optional: relative detectability vs chi_eff per mass window (pdet_chi.py)


def pdet_factor(m1, xg):
    if PDET is None:
        return np.ones_like(xg)
    name = ["A_lt12", "B_12_20", "C_20_45", "D_gt45"][int(np.digitize(m1, [12, 20, 45]))]
    c, p = PDET["centers"], PDET[name]
    ok = np.isfinite(p)
    return np.interp(xg, c[ok], p[ok])


def null_test(gauss, pe_prior, pop, nsim=2000, cuts=tuple(CRITERIA)):
    """Draw each event's true chi_eff from LVK's population with the chi_eff<0 part removed,
    add that event's own measurement noise, and count how many would pass each Bayes-factor cut."""
    m1g, xg, R = pop
    xs = XS
    counts = {c: np.zeros(nsim, int) for c in cuts}
    flags = {c: [] for c in cuts}
    pos = xg >= 0
    for L, mu, sig, m1, q in gauss:
        prior = pe_prior(np.full_like(xs, q), xs)
        i = np.clip(np.searchsorted(m1g, m1), 0, len(m1g) - 1)
        # true values of DETECTED binaries: population x detectability
        cdfs = np.cumsum(R[:, i, :] * (pos * pdet_factor(m1, xg))[None, :], axis=1)
        cdfs /= cdfs[:, -1:]
        dr = RNG.integers(0, len(R), nsim)
        u = RNG.uniform(size=nsim)
        truth = np.array([np.interp(u[s], cdfs[dr[s]], xg) for s in range(nsim)])
        # the event's real likelihood shape, slid so it is centred on a noisy copy of the truth
        shift = truth + RNG.normal(0, sig, nsim) - mu
        idx = np.round(shift / (xs[1] - xs[0])).astype(int)
        pneg = np.empty(nsim)
        pm01 = np.empty(nsim)
        for s_, d in enumerate(idx):
            Ls = np.roll(L, d)
            if d > 0: Ls[:d] = 0
            elif d < 0: Ls[d:] = 0
            post = Ls * prior
            tot = post.sum()
            pneg[s_] = post[xs < 0].sum() / tot if tot > 0 else 0.5
            pm01[s_] = post[xs < -0.1].sum() / tot if tot > 0 else 0.0
        for c in cuts:
            f = CRITERIA[c](pneg, pm01)
            counts[c] += f
            flags[c].append(f)
    return counts, {c: np.array(v) for c, v in flags.items()}


def main():
    global PDET
    samples_dir, pop_file, outdir = sys.argv[1:4]
    if len(sys.argv) > 4:
        PDET = dict(np.load(sys.argv[4]))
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
    is_bbh = [np.median(np.load(f)["mass_2_source"]) > 3 for f in files]
    counts, flags = null_test([g for g, b in zip(gauss, is_bbh) if b], pe_prior, pop)
    m1_bbh = np.array([g[3] for g, b in zip(gauss, is_bbh) if b])
    ev_bbh = [os.path.basename(f)[:-4] for f, b in zip(files, is_bbh) if b]
    pn = np.array([r["p_neg"] for r in bbh]); pm = np.array([r["p_lt_m01"] for r in bbh])
    tests = {}
    for c, fn in CRITERIA.items():
        o = int(fn(pn, pm).sum())
        tests[c] = dict(observed=o, events=[r["event"] for r, k in zip(bbh, fn(pn, pm)) if k],
                        noise_only_mean=float(counts[c].mean()),
                        noise_only_90=np.quantile(counts[c], [0.05, 0.95]).tolist(),
                        p_value=float(np.mean(counts[c] >= o)))
    # same tests, split by primary-mass region (LVK GWTC-6 regions A-D, Fig. 9)
    regions = {"A_lt12": (0, 12), "B_12_20": (12, 20), "C_20_45": (20, 45), "D_gt45": (45, 1e9)}
    byev = {r["event"]: r for r in bbh}
    pn2 = np.array([byev[e]["p_neg"] for e in ev_bbh]); pm2 = np.array([byev[e]["p_lt_m01"] for e in ev_bbh])
    by_region = {}
    for c in ("p_lt_m01_gt50", "bf_gt10_and_p_lt_m01_gt50", "bf_gt10"):
        obs_f = CRITERIA[c](pn2, pm2)
        for name, (lo, hi) in regions.items():
            m = (m1_bbh >= lo) & (m1_bbh < hi)
            sim = flags[c][m].sum(0)
            o = int(obs_f[m].sum())
            by_region[f"{c}|{name}"] = dict(n_events=int(m.sum()), observed=o, noise_only_mean=float(sim.mean()),
                                            p_value=float(np.mean(sim >= o)),
                                            events=[e for e, k, mm in zip(ev_bbh, obs_f, m) if k and mm])
    summary = dict(
        n_events=len(rows), n_bbh=len(bbh), by_mass_region=by_region,
        ln_bf_tail_total_90=list(np.quantile(np.sum([l for l, f in zip(LNR, files)
                                 if np.median(np.load(f)["mass_2_source"]) > 3], axis=0), [0.05, 0.5, 0.95]).round(2)),
        top_needers=[(r["event"], round(r["ln_need_neg"], 2)) for r in sorted(bbh, key=lambda r: -r["ln_need_neg"])[:10]],
        expected_wrong_way_pop=float(sum(r["p_neg_pop"] for r in bbh)),
        null_tests=tests,
    )
    json.dump(summary, open(os.path.join(outdir, "summary.json"), "w"), indent=1)
    np.savez_compressed(os.path.join(outdir, "chi_eff_likelihoods.npz"), grid=XS,
                        events=np.array([os.path.basename(f)[:-4] for f in files]),
                        L=np.array([g[0] for g in gauss]),
                        m1=np.array([g[3] for g in gauss]), q=np.array([g[4] for g in gauss]),
                        m2=np.array([np.median(np.load(f)["mass_2_source"]) for f in files]))
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
