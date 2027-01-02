"""How many 'confident rebels' would we count if we already knew the answer?

Builds thousands of fake catalogues with the same 297 mergers and the same measurement noise, in two worlds:
  mirror : nobody spins wrong-way (LVK's GWTC-6.0 chi_eff population with everything below zero removed)
  lvk    : LVK's population as published, wrong-way spinners included
and compares the number of confident rebels with the real sky, overall, in LVK's own four mass regions
(edges read from their GTwoU fit by lvk_gtwou.py), and for the best window anyone could have picked.

Usage: python mirror_universe.py LIKELIHOODS.npz CENSUS.csv ChiEffMixture_VarCut1.h5 pdet_chi.npz OUT.json [A|B B|C C|D]
"""
import csv, json, sys
import numpy as np
from census import build_pe_prior, load_population, XS

rng = np.random.default_rng(20261226)
NSIM = 20000


def shift_table(L, prior):
    """P(chi_eff<0) and P(chi_eff<-0.1) for this event's likelihood slid by every whole number of grid steps."""
    n = len(XS)
    d = np.arange(-(n - 1), n)
    idx = np.arange(n)[None, :] - d[:, None]
    ok = (idx >= 0) & (idx < n)
    post = np.where(ok, L[np.clip(idx, 0, n - 1)], 0.0) * prior[None, :]
    tot = np.maximum(post.sum(1), 1e-300)
    return d, post[:, XS < 0].sum(1) / tot, post[:, XS < -0.1].sum(1) / tot


def main():
    lik, census, popfile, pdetfile, out = sys.argv[1:6]
    edges = [float(x) for x in sys.argv[6:9]] or [12.0, 20.0, 45.0]
    z = np.load(lik)
    bbh = z["m2"] > 3
    ev, Ls, m1, q = z["events"][bbh], z["L"][bbh], z["m1"][bbh], z["q"][bbh]
    rows = {r["event"]: r for r in csv.DictReader(open(census))}
    pe_prior = build_pe_prior(ndraw=2_000_000)
    m1g, xg, R = load_population(popfile)
    pdet = dict(np.load(pdetfile))
    # the real sky, using the published samples
    pn = np.array([float(rows[e]["p_neg"]) for e in ev])
    pm = np.array([float(rows[e]["p_lt_m01"]) for e in ev])
    seen = (pn / np.maximum(1 - pn, 1e-9) > 10) & (pm > 0.5)
    n_ev = len(ev)
    flags = {w: np.zeros((n_ev, NSIM), bool) for w in ("mirror", "lvk")}
    logodds = {w: np.zeros((n_ev, NSIM), np.float32) for w in ("mirror", "lvk")}
    grid_odds = np.zeros(n_ev)
    names = ["A_lt12", "B_12_20", "C_20_45", "D_gt45"]
    for i in range(n_ev):
        prior = pe_prior(np.full_like(XS, q[i]), XS)
        d, tn, tm = shift_table(Ls[i], prior)
        p0 = tn[d == 0][0]
        grid_odds[i] = np.log(max(p0, 1e-9) / max(1 - p0, 1e-9))
        L = Ls[i] / Ls[i].sum()
        mu = (L * XS).sum()
        sig = np.sqrt((L * (XS - mu) ** 2).sum())
        k = np.clip(np.searchsorted(m1g, m1[i]), 0, len(m1g) - 1)
        c, p = pdet["centers"], pdet[names[int(np.digitize(m1[i], [12, 20, 45]))]]
        good = np.isfinite(p)
        det = np.interp(xg, c[good], p[good])
        for w in flags:
            cdf = np.cumsum(R[:, k, :] * det * ((xg >= 0) if w == "mirror" else 1.0), axis=1)
            cdf /= cdf[:, -1:]
            dr, u = rng.integers(0, len(R), NSIM), rng.uniform(size=NSIM)
            j = (cdf[dr] < u[:, None]).sum(1).clip(0, len(xg) - 1)
            truth = xg[j] + rng.uniform(-0.5, 0.5, NSIM) * (xg[1] - xg[0])
            if w == "mirror":
                truth = np.abs(truth)
            s = np.round((truth + rng.normal(0, sig, NSIM) - mu) / (XS[1] - XS[0])).astype(int)
            s = np.clip(s, d[0], d[-1]) - d[0]
            a, b = tn[s], tm[s]
            lo = np.log(np.maximum(a, 1e-9) / np.maximum(1 - a, 1e-9))
            flags[w][i] = (lo > np.log(10)) & (b > 0.5)
            logodds[w][i] = np.where(b > 0.5, lo, -9)
    res = {"n_events": int(n_ev), "seen": sorted(ev[seen].tolist()), "windows": {}}

    def compare(mask):
        o = int(seen[mask].sum())
        r = {"mergers": int(mask.sum()), "seen": o, "who": ev[mask & seen].tolist()}
        for w in flags:
            c = flags[w][mask].sum(0)
            r[w] = {"expected": round(float(c.mean()), 2), "range90": np.quantile(c, [0.05, 0.95]).tolist(),
                    "P(at least this many)": round(float((c >= o).mean()), 4), "P(at most this many)": round(float((c <= o).mean()), 4)}
        return r

    res["windows"]["all masses"] = compare(np.ones(n_ev, bool))
    for tag, e in (("LVK edges", edges), ("round edges", [12, 20, 45])):
        full = [0, *e, 1e9]
        for a, b in zip(full[:-1], full[1:]):
            res["windows"][f"{tag}: {a:g}-{b if b < 1e8 else 'up'}"] = compare((m1 >= a) & (m1 < b))
    no = ev != "GW241110_124123"
    res["windows"]["LVK region B without GW241110"] = compare((m1 >= edges[0]) & (m1 < edges[1]) & no)
    # the strongest single cases
    top = np.sort(grid_odds[seen])[::-1]
    for w in flags:
        srt = -np.sort(-logodds[w], axis=0)[:3]
        res[f"strongest cases, {w}"] = {
            f"P(rank {r + 1} at least as strong as ours, {np.exp(top[r]):.0f}:1)": round(float((srt[r] >= top[r]).mean()), 4)
            for r in range(3)}
    # the best mass window anyone could have picked (every start/stop on a 28 x 28 log grid)
    order = np.argsort(m1)
    sm = m1[order]
    cuts = np.unique(np.searchsorted(sm, np.geomspace(5, 120, 28)))
    csum = {w: np.vstack([np.zeros(NSIM, np.int16), np.cumsum(flags[w][order], axis=0, dtype=np.int16)]) for w in ("mirror",)}
    ssum = np.r_[0, np.cumsum(seen[order])]
    best_real, best_sim, where = 1.0, np.ones(NSIM), None
    for ia, a in enumerate(cuts):
        for b in cuts[ia + 1:]:
            if b - a < 8:
                continue
            c = csum["mirror"][b] - csum["mirror"][a]
            tail = np.bincount(c, minlength=64)[::-1].cumsum()[::-1] / NSIM         # P(count >= k)
            pr = tail[ssum[b] - ssum[a]]
            if pr < best_real:
                best_real, where = pr, (round(float(sm[a]), 1), round(float(sm[b - 1]), 1), int(b - a), int(ssum[b] - ssum[a]), float(c.mean()))
            best_sim = np.minimum(best_sim, tail[c])
    res["best window anywhere"] = {
        "from_Msun": where[0], "to_Msun": where[1], "mergers": where[2], "seen": where[3], "expected in mirror": round(where[4], 2),
        "local p": float(best_real), "p after trying every window": float(np.mean(best_sim <= best_real))}
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
