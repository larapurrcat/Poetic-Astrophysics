"""A bet that future mergers can settle: how common are clearly backwards pairs between 20 and 45 suns?

LVK's two crowd models (GWTC-6.0 population release) disagree about how many pairs near the weight of GW250813 are
clearly backwards (chi_eff < -0.1), and that decides what to believe about GW250813. This script freezes both
predictions (each model averaged over its own uncertainty), allows for the pairs our detectors miss, and simulates how
many more mergers it takes until one model is 10 times likelier than the other.

Usage: python bet.py LIKELIHOODS.npz PDET.npz ChiEffMixture_VarCut1.h5 GTWOU_DIR OUT.json     freeze the bet
       python bet.py --score BET.json NEW_LIKELIHOODS.npz                                     keep score with new mergers
(LIKELIHOODS.npz comes from census.py, PDET.npz from pdet_chi.py, GTWOU_DIR from lvk_gtwou.py)
"""
import json, os, sys
import numpy as np

LIGHT, HEAVY, OURS, CLEARLY, ODDS = 20, 45, 34, -0.1, 10       # suns, suns, GW250813's heavier hole, chi_eff, to 1
CHI = np.round(np.linspace(-1, 1, 201), 2)
MASS = np.arange(LIGHT, HEAVY + 1, 1.0)
MODELS = ("lvk_a", "lvk_b")


def window(path):
    d = np.load(path)
    k = (d["m2"] > 3) & (d["m1"] >= LIGHT) & (d["m1"] < HEAVY)
    return d["m1"][k], np.array([np.interp(CHI, d["grid"], row) for row in d["L"][k]])


def row_of(m1):
    return np.clip(np.rint(np.asarray(m1) - LIGHT).astype(int), 0, len(MASS) - 1)


def gain(bet, m1, L):
    """ln odds that each merger adds for lvk_b over lvk_a (chance of the data, divided by the share of pairs we hear)."""
    ear, ln = np.array(bet["ear"]), []
    for k in MODELS:
        p = np.array(bet["crowd"][k])[row_of(m1)]
        ln.append(np.log((L * p).sum(1) / (p @ ear)))
    return ln[1] - ln[0]


def freeze(likelihoods, pdet, mixture_file, gtwou_dir, out):
    from census import load_population, pop_pdf
    from crowd_odds import gtwou_pdf, spread
    pop, g = load_population(mixture_file), dict(np.load(os.path.join(gtwou_dir, "GTwoU_VarCut1_draws.npz")))
    m1, L = window(likelihoods)
    d = np.load(pdet)
    ok = np.isfinite(d["C_20_45"])
    ear = np.interp(CHI, d["centers"][ok], d["C_20_45"][ok])                        # how well we hear each chi_eff
    clear = CHI < CLEARLY - 1e-9
    bet = {"suns": MASS.tolist(), "chi_eff": CHI.tolist(), "ear": np.round(ear, 4).tolist(), "crowd": {},
           "share clearly backwards at 34 suns": {}, "clearly backwards among the next 150 heard": {}}
    for name, f in ((MODELS[0], lambda m: pop_pdf(*pop, np.full_like(CHI, m), CHI)), (MODELS[1], lambda m: gtwou_pdf(g, m, CHI))):
        p = np.array([f(m) for m in MASS])                                          # (suns, fitted crowds, chi_eff)
        p /= p.sum(2, keepdims=True)
        bet["share clearly backwards at 34 suns"][name] = spread(p[OURS - LIGHT][:, clear].sum(1))
        heard = p * ear
        share = heard[..., clear].sum(2) / heard.sum(2)
        bet["clearly backwards among the next 150 heard"][name] = [round(150 * x, 1) for x in spread(share[row_of(m1)].mean(0))]
        bet["crowd"][name] = np.round(p.mean(1), 6).tolist()
    mean = (L * CHI).sum(1) / L.sum(1)
    error = np.sqrt((L * (CHI - mean[:, None]) ** 2).sum(1) / L.sum(1))
    bet.update({"mergers so far": len(m1), "typical error on chi_eff": round(float(np.median(error)), 3),
                "odds today for lvk_a over lvk_b": round(float(np.exp(-gain(bet, m1, L).sum())), 1), "chance of an answer": {}})
    rng, runs, n = np.random.default_rng(4), 2000, np.array([25, 50, 100, 150, 200, 300, 400, 600])
    for truth in MODELS:
        pick = rng.integers(len(m1), size=40000)                                    # masses and errors of real mergers
        cdf = np.cumsum(np.array(bet["crowd"][truth])[row_of(m1[pick])] * ear, 1)
        true = CHI[(rng.random((len(pick), 1)) * cdf[:, -1:] > cdf).sum(1)]
        seen = true + rng.normal(0, error[pick])
        mock = np.exp(-0.5 * ((CHI - seen[:, None]) / error[pick][:, None]) ** 2) * ear
        s = gain(bet, m1[pick], mock) * (1 if truth == MODELS[1] else -1)
        total = np.cumsum(rng.choice(s, (runs, n[-1])), 1)[:, n - 1]
        bet["chance of an answer"][f"if {truth} is right"] = {f"{k} more mergers": round(float(c), 2) for k, c in zip(n, (total > np.log(ODDS)).mean(0))}
    json.dump(bet, open(out, "w"))
    print(json.dumps({k: v for k, v in bet.items() if k not in ("crowd", "suns", "chi_eff", "ear")}, indent=1))


def score(bet_file, new):
    s = gain(json.load(open(bet_file)), *window(new))
    print(f"{len(s)} mergers between {LIGHT} and {HEAVY} suns: {np.exp(-s.sum()):.2g} to 1 for lvk_a over lvk_b (settled at {ODDS} to 1, or 1 to {ODDS})")


if __name__ == "__main__":
    score(*sys.argv[2:4]) if sys.argv[1] == "--score" else freeze(*sys.argv[1:6])
