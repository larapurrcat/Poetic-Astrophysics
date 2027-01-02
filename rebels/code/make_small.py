"""Fills the folder of small text files that check.py reads, from the full results. Called by check.py --make."""
import csv, json, os, shutil
import numpy as np
from check import CHI

BUILT_ON = ("00", "01", "02", "07", "10")                      # the practice fakes we looked at while building the second method
TESTS = {"full": "all of it, longer", "only_H": "Hanford alone", "only_L": "Livingston alone", "mute_20": "without 20-40 Hz", "mute_40": "without 40-80 Hz",
         "mute_80": "without 80-160 Hz", "mute_160": "without the notes above 160 Hz"}


def write(folder, name, rows, columns=None):
    with open(os.path.join(folder, name), "w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, columns or rows[0].keys(), lineterminator="\n")
        w.writeheader(); w.writerows(rows)


def catalogue(results, mixture_file, folder):
    from census import build_pe_prior, load_population
    z, census = np.load(os.path.join(results, "chi_eff_likelihoods.npz")), {r["event"]: r for r in csv.DictReader(open(os.path.join(results, "census.csv")))}
    names, rows = ["%.2f" % c for c in CHI], []
    for i in np.argsort(z["events"]):
        ev = z["events"][i]
        if z["m2"][i] <= 3:
            continue                                               # not a black hole pair
        fine = np.pad(z["L"][i], 2, mode="edge")                   # four fine steps make one of ours
        L = np.convolve(fine, [0.125, 0.25, 0.25, 0.25, 0.125], "valid")[::4]
        rows.append({"event": ev, "m1": "%.1f" % z["m1"][i], "q": "%.2f" % z["q"][i], "backwards": "%.4f" % float(census[ev]["p_neg"]),
                     "clearly": "%.4f" % float(census[ev]["p_lt_m01"]), **dict(zip(names, np.round(999 * L / L.max()).astype(int)))})
    write(folder, "catalogue.csv", rows)
    prior, rows = build_pe_prior(ndraw=8_000_000), []
    for q in np.linspace(0.05, 1, 20):
        near = [(min(max(q + d, 0.021), 0.999), e) for d in (-0.02, -0.01, 0, 0.01, 0.02) for e in (-0.004, 0, 0.004)]
        p = np.mean([prior(np.full_like(CHI, a), np.clip(CHI + e, -1, 1)) for a, e in near], 0)
        rows.append({"q": "%.2f" % q, **dict(zip(names, ("%.4g" % x for x in (p + p[::-1]) / 2)))})
    write(folder, "prior.csv", rows)
    m1, x, R = load_population(mixture_file)
    heard, rows = np.load(os.path.join(results, "pdet_chi.npz")), []
    for m in np.r_[np.arange(5, 20), np.arange(20, 50, 2.5), np.arange(50, 121, 10)]:
        ear = heard[("A_lt12", "B_12_20", "C_20_45", "D_gt45")[int(np.digitize(m, [12, 20, 45]))]]
        ok, k = np.isfinite(ear), np.clip(np.searchsorted(m1, m), 0, len(m1) - 1)
        p = np.interp(CHI, x, R[:, k].mean(0)) * np.interp(CHI, heard["centers"][ok], ear[ok])
        rows.append({"m1": "%.1f" % m, **dict(zip(names, ("%.4g" % v for v in p / p.sum())))})
    write(folder, "crowd.csv", rows)


def make(results, final_runs, folder, mixture_file=os.environ.get("MIXTURE", "ChiEffMixture_VarCut1.h5")):
    os.makedirs(folder, exist_ok=True)
    checks = os.path.join(results, "checks")
    load = lambda name: json.load(open(os.path.join(checks, name)))
    catalogue(results, mixture_file, folder)
    edge, share = np.round(np.linspace(-1, 1, 201), 2), {}
    for r in csv.DictReader(open(os.path.join(results, "scorecard.csv"))):
        d = np.load(os.path.join(final_runs, r["event"], "samples.npz"))
        share[r["event"][:8]] = np.histogram(d["chi_eff"], edge, weights=d["weights"] / d["weights"].sum())[0]
    write(folder, "measured.csv", [{"chi_eff from": a, "chi_eff up to": b, **{e: "%.6f" % s[i] for e, s in share.items()}}
                                   for i, (a, b) in enumerate(zip(edge[:-1], edge[1:]))])
    rows = [{"who": "GW241110", "true chi_eff": "", "edge": "%.4f" % load("false_alarm_test.json")["GW241110"]["edge"]}]
    rows += [{"who": "hidden", "true chi_eff": r["true chi_eff"], "edge": r["edge"]} for r in csv.DictReader(open(os.path.join(checks, "false_alarm_fakes.csv")))]
    write(folder, "false_alarms.csv", rows)
    rows = []
    for method, name in (("first", "practice_first_ruler.json"), ("second", "practice_second_ruler.json")):
        rows += [{"method": method, "fake": r["fake"], "used to build the second method": "yes" if r["fake"] in BUILT_ON else "no", "true": r["true chi_eff"],
                  "low": r["low"], "middle": r["middle"], "high": r["high"]} for r in load(name)["each fake"]]
    write(folder, "practice.csv", rows)
    write(folder, "known.csv", [{"event": r["name"], "our low": r["ours"][0], "our middle": r["ours"][1], "our high": r["ours"][2], "LVK low": r["LVK"][0],
                                 "LVK middle": r["LVK"][1], "LVK high": r["LVK"][2]} for r in load("faint_known.json")["each"]])
    row = lambda kind, name, sure, chi, back, clearly, true="", low="", high="": {
        "kind": kind, "name": name, "chance to be real (LVK)": sure, "chi_eff low": chi[0], "chi_eff": chi[1], "chi_eff high": chi[2], "backwards": back, "clearly": clearly,
        "true": true, "fair low": low, "fair high": high}
    rows = []
    for kind, name in (("signal", "faint.csv"), ("noise", "faint_noise.csv")):
        rows += [row(kind, r["name"], r["p_astro"], [r["chi_eff_low"], r["chi_eff"], r["chi_eff_high"]], r["backwards"], r["clearly_backwards"])
                 for r in csv.DictReader(open(os.path.join(results, "faint", name)))]
    rows += [row("fake", r["fake"], "", r["chi_eff"], r["backwards"], r["clearly"], r["true chi_eff"], r["fair"][0], r["fair"][2]) for r in load("faint_fakes.json")["each"]]
    write(folder, "faint.csv", rows)
    columns = ["name", "test", "chi_eff low", "chi_eff", "chi_eff high", "backwards", "clearly", "independent samples"]
    if os.path.exists(os.path.join(checks, "faint_suspects.json")):
        write(folder, "suspects.csv", [dict(zip(columns, (name, words, *t["chi_eff"], t["backwards"], t["clearly"], t["independent samples"])))
                                       for name, r in load("faint_suspects.json").items() for test, words in TESTS.items() for t in [r["tests"][test]]], columns)
    write(folder, "witness.csv", [{"kind": kind, "name": name, **{f"ln evidence, {k}": v for k, v in zip(("both LIGO detectors", "Hanford alone", "Livingston alone"), r["ln evidence for a merger"].values())}}
                                  for kind, group in load("second_witness.json").items() for name, r in group.items()])
    write(folder, "seven.csv", json.load(open(os.path.join(results, "search", "the_seven.json"))))
    shutil.copy(os.path.join(results, "search", "hidden_mergers.csv"), os.path.join(folder, "hidden.csv"))
    shutil.copy(os.path.join(results, "scorecard.csv"), folder)
    shutil.copy(os.path.join(checks, "bet.json"), folder)
