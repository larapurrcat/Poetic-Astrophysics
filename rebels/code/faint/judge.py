"""Judge the faint signals by the rules in FAINT_RULES.md.

  python judge.py table RUNS LIST.csv OUT.csv         one line per signal of a list, from the results of measure.py
  python judge.py known TABLE.csv KNOWN.csv OUT.json  check 1: do we find what LVK found?
  python judge.py fakes RUNS SIGNALS.csv OUT.json     check 2: do we find the spins we hid?
  python judge.py count TABLE.csv FAKES.json NOISE_TABLE.csv MIXTURE.h5 GTWOU_DIR OUT.json
                                                      checks 3 and 4: how many suspects are luck, and how likely is each to be real?
  python judge.py bet BET.json RUNS TABLE.csv OUT.json
                                                      which LVK crowd model expected these signals more?
RUNS holds one folder per signal or fake, written by measure.py.
"""
import csv, json, os, pathlib, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
from fair import fair_weights, random_chi, spread


def suspect(below, clearly):
    """The cut that picked the seven: more than 10 to 1 for below zero, better than even for clearly backwards."""
    return below > 10 / 11 and clearly > 0.5


def redshift(distance):
    """From distance (Mpc) to redshift, Planck 2015, as LVK does."""
    from astropy.cosmology import Planck15
    z = np.linspace(0, 5, 3000)
    return np.interp(distance, Planck15.luminosity_distance(z).value, z)


def save(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        w.writeheader(); w.writerows(rows)


def table(runs, listed, out):
    rows = []
    for r in csv.DictReader(open(listed)):
        folder = pathlib.Path(runs, r["name"])
        if not (folder / "result.json").exists():
            print("not measured yet:", r["name"])
            continue
        a, d = json.load(open(folder / "result.json")), np.load(folder / "samples.npz")
        w, z = d["weights"], redshift(d["d_luminosity"])
        (lo, mid, hi), (qlo, qmid, qhi) = a["chi_eff 5, 50, 95%"], a["q 5, 50, 95%"]
        m1, m2 = (spread(d[k] / (1 + z), w).round(1) for k in ("m1", "m2"))
        rows.append(dict(name=r["name"], gps=r["gps"], p_astro=r.get("p_astro", ""), snr=r["snr"], detectors=a["detectors"], chi_eff_low=lo, chi_eff=mid, chi_eff_high=hi,
                         backwards=a["backwards at all"], clearly_backwards=a["clearly backwards"], suspect=suspect(a["backwards at all"], a["clearly backwards"]),
                         clearly_backwards_simpler_recipe=a["with the simpler recipe"]["clearly backwards"], q_low=qlo, q=qmid, q_high=qhi,
                         m1_low=m1[0], m1=m1[1], m1_high=m1[2], m2_low=m2[0], m2=m2[1], m2_high=m2[2], distance_Mpc=int(spread(d["d_luminosity"], w)[1]),
                         ln_evidence=a["ln evidence"], fit=round(float(np.sqrt(2 * a["best fit (ln likelihood)"])), 2) if a["best fit (ln likelihood)"] > 0 else 0,
                         independent_samples=a["independent samples"]))
    save(out, rows)
    print(len(rows), "measured,", sum(r["suspect"] for r in rows), "suspects:", *(f"{r['name']} {r['chi_eff']:+.2f}" for r in rows if r["suspect"]))


def known(ours, theirs, out):
    ours, rows = {r["name"]: r for r in csv.DictReader(open(ours))}, []
    for r in csv.DictReader(open(theirs)):
        if r["name"] not in ours:
            continue
        a, b = (tuple(float(x[k]) for k in ks) for x, ks in ((ours[r["name"]], ("chi_eff_low", "chi_eff", "chi_eff_high")), (r, ("lvk_chi_low", "lvk_chi", "lvk_chi_high"))))
        half = (b[0] + b[1]) / 2 <= a[1] <= (b[1] + b[2]) / 2
        rows.append({"name": r["name"], "ours": a, "LVK": [round(x, 3) for x in b], "in the inner half": bool(half)})
        print(f"{r['name']} ours {a[1]:+.2f} ({a[0]:+.2f} to {a[2]:+.2f}) | LVK {b[1]:+.2f} ({b[0]:+.2f} to {b[2]:+.2f}) {'' if half else 'OUTSIDE'}")
    diff = np.array([r["ours"][1] - r["LVK"][1] for r in rows])
    size = np.array([(r["ours"][2] - r["ours"][0]) / (r["LVK"][2] - r["LVK"][0]) for r in rows])
    res = {"mergers": len(rows), "our middle value in the inner half of LVK's range": sum(r["in the inner half"] for r in rows), "rule": "at least 26 of 29",
           "ours minus LVK, average": round(float(diff.mean()), 3), "typical size": round(float(np.sqrt((diff ** 2).mean())), 3),
           "width of our range over LVK's": round(float(np.median(size)), 2), "each": rows}
    json.dump(res, open(out, "w"), indent=1)
    print({k: v for k, v in res.items() if k != "each"})


def fakes(runs, signals, out):
    snr = np.array([float(r["snr"]) for r in csv.DictReader(open(signals))])
    grid = np.linspace(4, 40, 1500)
    how_loud = np.exp(-0.5 * ((grid[:, None] - snr) / 0.25) ** 2).sum(1)              # the loudness of the signals they copy
    pool, rows = random_chi(0.3), []
    for f in sorted(pathlib.Path(runs).glob("*/result.json")):
        r, d = json.load(open(f)), np.load(f.with_name("samples.npz"))
        t = json.load(open(pathlib.Path(runs).parent / "truths" / (f.parent.name + ".json")))
        w = fair_weights(d, (-0.61, 0.41), (3, 200), lambda x: np.interp(x, grid, how_loud, 0, 0), pool=pool, each_ln=True)
        lo, mid, hi = spread(d["chi_eff"], w)
        rows.append({"fake": f.parent.name, "recording": r["event"], "true chi_eff": r["true chi_eff"],
                     "true m1": round(t["m1"] / (1 + float(redshift(t["d_luminosity"]))), 1), "loudness": r["loudness"], "chi_eff": r["chi_eff 5, 50, 95%"],
                     "backwards": r["backwards at all"], "clearly": r["clearly backwards"], "suspect": suspect(r["backwards at all"], r["clearly backwards"]),
                     "fair": [round(float(x), 3) for x in (lo, mid, hi)], "share below the truth": round(float(w[d["chi_eff"] < r["true chi_eff"]].sum()), 3)})
        x = rows[-1]
        print(x["fake"], f"{x['true chi_eff']:+.2f} | {x['chi_eff'][1]:+.2f} ({x['chi_eff'][0]:+.2f} to {x['chi_eff'][2]:+.2f}) | fair {mid:+.2f} ({lo:+.2f} to {hi:+.2f}) | share {x['share below the truth']:.2f}",
              "SUSPECT" if x["suspect"] else "", "" if 0.05 < x["share below the truth"] < 0.95 else "MISSED")
    p, c = (np.array([r[k] for r in rows]) for k in ("share below the truth", "true chi_eff"))
    s = np.array([r["suspect"] for r in rows])
    res = {"fakes": len(rows), "truth inside the 90% range": int(((p > 0.05) & (p < 0.95)).sum()), "rule": "at least 40 of 50",
           "suspects among fakes with chi_eff of 0 or more": [int(s[c >= 0].sum()), int((c >= 0).sum())],
           "suspects between -0.3 and 0": [int(s[(c < 0) & (c >= -0.3)].sum()), int(((c < 0) & (c >= -0.3)).sum())],
           "suspects below -0.3": [int(s[c < -0.3].sum()), int((c < -0.3).sum())], "each": rows}
    json.dump(res, open(out, "w"), indent=1)
    print({k: v for k, v in res.items() if k != "each"})


def count(ours, hidden, noise, mixture_file, gtwou_dir, out):
    """Suspects we would get if none of the signals spun backwards, and LVK's odds for each suspect after a second look."""
    from census import load_population, pop_pdf
    from crowd_odds import gtwou_pdf
    signals, noisy = ([*csv.DictReader(open(f))] for f in (ours, noise))
    f = json.load(open(hidden))["each"]
    chi, hit = np.array([r["true chi_eff"] for r in f]), np.array([r["suspect"] for r in f], float)
    m1 = np.array([r["true m1"] for r in f])
    mixture, gtwou = load_population(mixture_file), dict(np.load(os.path.join(gtwou_dir, "GTwoU_VarCut1_draws.npz")))
    crowds = {"lvk_a": pop_pdf(*mixture, m1, chi).mean(0), "lvk_b": gtwou_pdf(gtwou, m1, chi).mean(0)}   # the fakes are even in chi_eff
    hits, n = sum(r["suspect"] == "True" for r in noisy), len(noisy)
    p = np.array([min(float(r["p_astro"]), 0.999) for r in signals])
    res = {"signals": len(signals), "suspects": [r["name"] for r in signals if r["suspect"] == "True"], "real mergers among them, by LVK's estimate": round(float(p.sum()), 1),
           "noise signals": n, "suspects among the noise": hits}
    least = 0.5 / n                                                                  # nothing seen counts as half a case
    for name, w in crowds.items():
        ordinary = w * (chi >= 0)
        easy, real = max((ordinary * hit).sum() / ordinary.sum(), least), max((w * hit).sum() / w.sum(), least)
        res[name] = {"share of ordinary pairs that look backwards": round(float(easy), 4), "share of all real pairs that become suspects": round(float(real), 4),
                     "suspects if no signal spins backwards": round(float((p * easy + (1 - p) * max(hits, 0.5) / n).sum()), 1),
                     "chance to be real": {r["name"]: round(float(o / (1 + o)), 3) for r, x in zip(signals, p) if r["suspect"] == "True"
                                           for o in [x / (1 - x) * real / (max(hits, 0.5) / n)]}}
    res["chance to be real, the lower of the two"] = {k: min(res[c]["chance to be real"][k] for c in crowds) for k in res["suspects"]}
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res, indent=1))


def bet(bet_file, runs, ours, out):
    """Two LVK crowds, one question. A signal counts as a merger only as much as LVK believes in it."""
    import bet as B
    from census import build_pe_prior
    frozen, prior, rows = json.load(open(bet_file)), build_pe_prior(), []
    ear = np.array(frozen["ear"])
    for r in csv.DictReader(open(ours)):
        d, p, m1 = np.load(pathlib.Path(runs, r["name"], "samples.npz")), float(r["p_astro"]), float(r["m1"])
        if not B.LIGHT <= m1 < B.HEAVY:
            continue
        w, seen = d["weights"] / prior(d["q"], d["chi_eff"]), {}
        for k in B.MODELS:
            crowd = np.array(frozen["crowd"][k])[B.row_of(m1)]
            seen[k] = (w * np.interp(d["chi_eff"], B.CHI, crowd)).sum() / (crowd @ ear)
        middle = sum(seen.values()) / 2                                              # LVK's odds took no side between the two crowds
        seen = {k: p * x / middle + 1 - p for k, x in seen.items()}
        rows.append({"name": r["name"], "p_astro": p, "m1": m1, "ln odds for lvk_a": round(float(np.log(seen["lvk_a"] / seen["lvk_b"])), 3)})
    total = float(np.exp(sum(r["ln odds for lvk_a"] for r in rows)))
    json.dump({"signals between 20 and 45 suns": len(rows), "odds for lvk_a over lvk_b": round(total, 2), "each": rows}, open(out, "w"), indent=1)
    print(len(rows), "signals between 20 and 45 suns,", round(total, 2), "to 1 for lvk_a")


if __name__ == "__main__":
    {"table": table, "known": known, "fakes": fakes, "count": count, "bet": bet}[sys.argv[1]](*sys.argv[2:])
