"""How sure are we of each rebel once its neighbours weigh in? Three crowds, two questions.

Questions
  at all   is the effective spin below zero (chi_eff < 0)?
  clearly  is it below -0.1? Many ordinary pairs sit within 0.1 of zero, so "at all" alone says little.
Crowds
  strict   our own fit (sel_fit.py, model M4g): ordinary pairs can never dip below chi_eff = 0
  lvk_a    LVK GWTC-6.0 ChiEffMixture: ordinary pairs may sit slightly below zero
  lvk_b    LVK GWTC-6.0 GTwoU: the same, with spins free to change with mass (draws from lvk_gtwou.py)

The two LVK crowds re-weight LVK's public samples one by one. The strict crowd has a hard edge at zero, which
samples handle badly, so it uses the smoothed likelihoods from census.py. Every answer is [middle, 5%, 95%] over the
fitted crowds. GW241110 helped to shape the crowd it is judged by, so it is also judged by LVK's fit without it.

Usage: python crowd_odds.py LIKELIHOODS.npz SAMPLES_DIR ChiEffMixture_VarCut1.h5 GTWOU_DIR sel_M4g.npy OUT.json EVENT [...]
       (GTWOU_DIR holds GTwoU_VarCut1_draws.npz and GTwoU_no_GW241110_draws.npz from lvk_gtwou.py)
"""
import json, os, sys
import numpy as np
from scipy.stats import norm
from census import build_pe_prior, load_population, pop_pdf

CLEARLY, N_DRAWS = -0.1, 600


def spread(x):
    return [round(float(v), 4) for v in np.percentile(x, [50, 5, 95])]


def gtwou_pdf(d, m1, chi):
    """p(chi_eff | m1) in LVK's GTwoU fit, one row per fitted crowd: a bell curve plus a flat part on either side of zero."""
    rows = np.linspace(0, len(d["xi_G"]) - 1, N_DRAWS).astype(int)
    j = np.clip(np.searchsorted(d["mass"], m1), 0, len(d["mass"]) - 1)
    pick = lambda k: d[k][np.ix_(rows, np.atleast_1d(j))]
    ordinary, forward = pick("xi_G"), pick("xi_U")
    top, bottom = d["chieff_max_pos"][rows][:, None], d["chieff_min_neg"][rows][:, None]
    flat = forward * ((chi >= 0) & (chi < top)) / top + (1 - forward) * ((chi < 0) & (chi > bottom)) / -bottom
    return ordinary * norm.pdf(chi, pick("mu_chieff_m1"), pick("sigma_chieff_m1")) + (1 - ordinary) * flat


class Crowds:
    """LVK's two crowds, ready to re-weight the samples of any event."""

    def __init__(self, mixture_file, gtwou_dir):
        self.prior = build_pe_prior()
        self.mixture = load_population(mixture_file)
        self.gtwou = dict(np.load(os.path.join(gtwou_dir, "GTwoU_VarCut1_draws.npz")))
        self.without = dict(np.load(os.path.join(gtwou_dir, "GTwoU_no_GW241110_draws.npz")))

    def weights(self, event, chi, q, m1):
        """{crowd: weights with shape (fitted crowds, samples)}, each row adding up to 1."""
        p = {"lvk_a": pop_pdf(*self.mixture, m1, chi), "lvk_b": gtwou_pdf(self.gtwou, m1, chi)}
        if event.startswith("GW241110"):
            p["lvk_b without this event"] = gtwou_pdf(self.without, m1, chi)
        w = {k: v / self.prior(q, chi) for k, v in p.items()}
        return {k: v / v.sum(1, keepdims=True) for k, v in w.items()}


def main():
    from sel_fit import aligned, load_events
    lik, samples_dir, mixture_file, gtwou_dir, m4g, out = sys.argv[1:7]
    X, L, rnd, window, names = load_events(lik)
    names = [str(n) for n in names]
    crowds, neg, clear, res = Crowds(mixture_file, gtwou_dir), X < 0, X < CLEARLY, {}
    th = np.load(m4g)
    th = th[np.random.default_rng(5).choice(len(th), 1500, replace=False)]
    al = np.array([aligned(X, a, 10 ** b) for a, b in th[:, :2]])
    for ev in sys.argv[7:]:
        z = np.load(os.path.join(samples_dir, ev + ".npz"), allow_pickle=True)
        chi, q, m1 = z["chi_eff"], z["mass_ratio"], z["mass_1_source"]
        r = {"own data": {"at all": round(float(np.mean(chi < 0)), 4), "clearly": round(float(np.mean(chi < CLEARLY)), 4),
                          "middle chi_eff": round(float(np.median(chi)), 3)}}
        i = names.index(ev)
        k = int(window[i])
        f, g = th[:, 2 + k][:, None], th[:, [8, 6, 8, 7][k]][:, None]
        crowd = (1 - f) * al + f * 2 * ((1 - g) * rnd[i] * ~neg + g * rnd[i] * neg)
        w = crowd * L[i]
        r["strict"] = {"at all": spread(w[:, neg].sum(1) / w.sum(1)), "clearly": spread(w[:, clear].sum(1) / w.sum(1)),
                       "share of the crowd that is clearly backwards": spread(crowd[:, clear].sum(1) / crowd.sum(1))}
        order, middle = np.argsort(chi), np.full_like(X, np.median(m1))
        share = {"lvk_a": pop_pdf(*crowds.mixture, middle, X), "lvk_b": gtwou_pdf(crowds.gtwou, np.median(m1), X)}
        for name, w in crowds.weights(ev, chi, q, m1).items():
            r[name] = {"at all": spread(w[:, chi < 0].sum(1)), "clearly": spread(w[:, chi < CLEARLY].sum(1)),
                       "middle chi_eff": round(float(np.interp(0.5, np.cumsum(w.mean(0)[order]), chi[order])), 3)}
            if name in share:
                p = share[name]
                r[name]["share of the crowd that is clearly backwards"] = spread(p[:, clear].sum(1) / p.sum(1))
        res[ev] = r
        print(ev, json.dumps(r), flush=True)
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
