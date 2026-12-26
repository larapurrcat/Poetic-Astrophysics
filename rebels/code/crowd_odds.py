"""How sure are we of each rebel once the crowd is taken into account? Three different crowds.

  strict  our own fit (sel_fit.py, model M4g): ordinary pairs can never dip below chi_eff = 0
  lvk_a   LVK GWTC-6.0 ChiEffMixture: ordinary pairs may sit slightly below zero (values from census.csv)
  lvk_b   LVK GWTC-6.0 GTwoU: the same, with spins free to change with mass (draws from lvk_gtwou.py)
Also: the share of pairs around GW250813's mass that spin as backwards as chi_eff < -0.1 in 'strict' and 'lvk_b'.

Usage: python crowd_odds.py LIKELIHOODS.npz CENSUS.csv sel_M4g.npy GTwoU_VarCut1_draws.npz OUT.json EVENT [EVENT ...]
"""
import csv, json, sys
import numpy as np
from scipy.stats import norm
from sel_fit import aligned, load_events

pct = lambda x: [round(float(v), 4) for v in np.nanpercentile(x, [50, 5, 95])]


def main():
    lik, census, m4g, gtwou, out = sys.argv[1:6]
    X, L, rnd, w_ev, names = load_events(lik)
    names = [str(n) for n in names]
    rows = {r["event"]: r for r in csv.DictReader(open(census))}
    m1 = dict(zip([str(e) for e in np.load(lik)["events"]], np.load(lik)["m1"]))
    th = np.load(m4g)
    th = th[np.random.default_rng(5).choice(len(th), 1500, replace=False)]
    al = np.array([aligned(X, a, 10 ** b) for a, b in th[:, :2]])
    d = dict(np.load(gtwou))
    neg, res = X < 0, {}
    for ev in sys.argv[6:]:
        i = names.index(ev)
        k = int(w_ev[i])
        f, g = th[:, 2 + k][:, None], th[:, [8, 6, 8, 7][k]][:, None]
        strict = (1 - f) * al + f * 2 * ((1 - g) * rnd[i] * ~neg + g * rnd[i] * neg)
        j = int(np.argmin(abs(d["mass"] - m1[ev])))
        xg, xu = d["xi_G"][:, j][:, None], d["xi_U"][:, j][:, None]
        hi, lo = d["chieff_max_pos"][:, None], d["chieff_min_neg"][:, None]
        lvk = xg * norm.pdf(X, d["mu_chieff_m1"][:, j][:, None], d["sigma_chieff_m1"][:, j][:, None]) + (1 - xg) * (
            xu * ((X >= 0) & (X < hi)) / hi + (1 - xu) * ((X < 0) & (X > lo)) / -lo)
        r = {"own data": float(rows[ev]["p_neg"])}
        for name, p in (("strict", strict), ("lvk_b", lvk)):
            w = p * L[i]
            r[name] = pct(w[:, neg].sum(1) / w.sum(1))
            r[name + ": share of the crowd below -0.1"] = pct(p[:, X < -0.1].sum(1) / p.sum(1))
        r["lvk_a"] = [float(rows[ev][c]) for c in ("p_neg_pop", "p_neg_pop_lo", "p_neg_pop_hi")]
        res[ev] = r
        print(ev, json.dumps(r), flush=True)
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
