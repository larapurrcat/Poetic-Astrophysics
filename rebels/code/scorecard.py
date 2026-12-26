"""One row per rebel: the chance (%) that its spins point against the orbit, under every test.

A muted-notes run counts only if at least 100 independent samples survive the re-weighting.
Grades (chosen after seeing the numbers): firm = 90% or more in every test of the event's own data and under both
LVK crowd models, leaning = 80% or more, shaky = below 80% somewhere. Our own harsh crowd model is listed, not graded.

Usage: python scorecard.py RESULTS_DIR OUT.csv
"""
import csv, json, os, sys

EVENTS = ["GW241110_124123", "GW250813_021200", "GW230723_101834", "GW241225_082815", "GW241127_061008",
          "GW250818_020858", "GW240920_073424"]
MIN_SAMPLES = 100


def main(res, out):
    folder = os.path.join(res, "checks") if os.path.isdir(os.path.join(res, "checks")) else res   # repo or flat copy
    read = lambda n: json.load(open(os.path.join(folder, n)))
    census = {r["event"]: r for r in csv.DictReader(open(os.path.join(res, "census.csv")))}
    waves = list(csv.DictReader(open(os.path.join(res, "waveform_check.csv"))))
    mute, crowd, glitch = read("mute_test.json"), read("crowd_odds.json"), read("glitch_check.json")
    pc = lambda x: round(100 * float(x), 1)
    rows = []
    for ev in EVENTS:
        own = pc(census[ev]["p_neg"])
        w = [pc(r["p_neg"]) for r in waves if r["event"] == ev]
        m = [pc(v["p_neg"]) for k, v in mute[ev].items() if "muted" in k and v["effective samples"] >= MIN_SAMPLES]
        lvk = [pc(crowd[ev][k][0]) for k in ("lvk_a", "lvk_b")]
        worst = min([own] + w + m + lvk)
        streams = [v for v in glitch[ev].values() if "snr" in v]
        rows.append({"event": ev, "m1_suns": round(float(census[ev]["m1_source"])), "m2_suns": round(float(census[ev]["m2_source"])),
                     "own_data": own, "waveforms_min": min(w), "waveforms_max": max(w), "n_waveforms": len(w),
                     "muted_min": min(m), "muted_max": max(m), "n_muted_runs": len(m),
                     "lvk_ChiEffMixture": lvk[0], "lvk_GTwoU": lvk[1],
                     "harsh_crowd": pc(crowd[ev]["strict"][0]), "harsh_crowd_lo90": pc(crowd[ev]["strict"][1]),
                     "harsh_crowd_hi90": pc(crowd[ev]["strict"][2]),
                     "detectors_checked": len(streams), "smallest_leftover_p": round(min(s["leftover p"] for s in streams), 2),
                     "largest_chi2": round(max(s["chisq"] for s in streams), 2),
                     "grade": "firm" if worst >= 90 else "leaning" if worst >= 80 else "shaky"})
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, rows[0].keys()); w.writeheader(); w.writerows(rows)
    for r in rows:
        print(" ".join(f"{v}" for v in r.values()))


if __name__ == "__main__":
    main(*sys.argv[1:3])
