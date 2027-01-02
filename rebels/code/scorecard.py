"""One row per rebel, two questions, every test side by side (all numbers are chances in %).

  at_all_*   the effective spin is below zero (chi_eff < 0)
  clearly_*  it is below -0.1, so well past sideways

A muted-notes run counts only if at least 100 independent samples survive the re-weighting.
Grades use the harder question, "clearly", and the worst answer among LVK's data for the event, our own measurement from the raw
recordings (measure.py, RESULTS_DIR/own), the other waveforms, the muted-notes runs and LVK's two crowd models: strong = 90% or
more, leaning = better than even, open = worse than even. Our own harsh crowd model is listed, not graded. We chose these limits
after seeing LVK's numbers. Our own measurements came later (28 December). They can only lower a grade.

Usage: python scorecard.py RESULTS_DIR OUT.csv
"""
import csv, json, os, sys

EVENTS = ["GW241110_124123", "GW241225_082815", "GW230723_101834", "GW241127_061008", "GW250818_020858",
          "GW250813_021200", "GW240920_073424"]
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
        muted = [v for k, v in mute[ev].items() if "muted" in k and v["effective samples"] >= MIN_SAMPLES]
        models = [r for r in waves if r["event"] == ev]
        row = {"event": ev, "m1_suns": round(float(census[ev]["m1_source"])), "m2_suns": round(float(census[ev]["m2_source"]))}
        for ask, key, in_census, in_mute in (("at_all", "at all", "p_neg", "p_neg"), ("clearly", "clearly", "p_lt_m01", "p_below_-0.1")):
            own, w = pc(census[ev][in_census]), [pc(r[in_census]) for r in models]
            m, lvk = [pc(v[in_mute]) for v in muted], [pc(crowd[ev][k][key][0]) for k in ("lvk_a", "lvk_b")]
            middle, low, high = map(pc, crowd[ev]["strict"][key])
            row.update({f"{ask}_own_data": own, f"{ask}_waveforms_min": min(w), f"{ask}_waveforms_max": max(w),
                        f"{ask}_muted_min": min(m), f"{ask}_muted_max": max(m),
                        f"{ask}_lvk_ChiEffMixture": lvk[0], f"{ask}_lvk_GTwoU": lvk[1],
                        f"{ask}_harsh_crowd": middle, f"{ask}_harsh_crowd_lo90": low, f"{ask}_harsh_crowd_hi90": high})
            worst, again = min([own] + w + m + lvk), os.path.join(res, "own", ev + ".json")
            if os.path.exists(again):
                ours = row[f"{ask}_our_measurement"] = pc(json.load(open(again))["backwards " + key if key == "at all" else key + " backwards"])
                worst = min(worst, ours)
        streams = [v for v in glitch[ev].values() if "snr" in v]
        row.update({"n_waveforms": len(models), "n_muted_runs": len(muted), "detectors_checked": len(streams),
                    "smallest_leftover_p": round(min(s["leftover p"] for s in streams), 2),
                    "largest_chi2": round(max(s["chisq"] for s in streams), 2),
                    "worst_clearly": worst, "grade": "strong" if worst >= 90 else "leaning" if worst >= 50 else "open"})
        rows.append(row)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, rows[0].keys()); w.writeheader(); w.writerows(rows)
    for r in rows:
        print(" ".join(f"{v}" for v in r.values()))


if __name__ == "__main__":
    main(*sys.argv[1:3])
