"""The half-heard signals we measure: everything in LVK's O4b and O4c search lists that is more likely a merger than noise
(p_astro of at least 0.5) and has no published measurement of its spins.

Usage: python pick.py TRIGGERS.csv BEST.csv SIGNALS.csv NOISE.csv
TRIGGERS.csv and BEST.csv are the tables of kinship/scripts/faint (lists.py, and search.py best).
NOISE.csv: 40 signals from the same lists that are almost surely noise (p_astro below 0.05), each one the closest match in
weight, loudness and number of detectors to one of ours. They show what noise does to our measurement.
"""
import csv, math, sys


def number(x):
    return float(x) if x not in ("", "nan", "None") else float("nan")


def row(r, best):
    m1, m2, s1, s2 = (number(r[k]) for k in ("m1", "m2", "s1z", "s2z"))
    b = best[r["name"]]
    return dict(run=r["run"], name=r["name"], gps=r["gps"], p_astro=round(number(r["p_astro"]), 3), far_per_year=round(number(r["far_per_day"]) * 365.25, 2),
                snr=round(number(r["snr"]), 2), searches=r["pipelines"].replace(",", " "), detectors=r["instruments"].replace(",", " "),
                search_m1=round(m1, 1), search_m2=round(m2, 1), search_chi=round((m1 * s1 + m2 * s2) / (m1 + m2), 3),
                chirp_mass=round((m1 * m2) ** 0.6 / (m1 + m2) ** 0.2, 2), template_chirp_mass=b["best_chirp"], template_snr=b["best"])


def save(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        w.writeheader(); w.writerows(rows)


triggers, best_file, signals, noise = sys.argv[1:]
best = {r["name"]: r for r in csv.DictReader(open(best_file))}
ours, quiet, left_out = [], [], []
for r in csv.DictReader(open(triggers)):
    p, light = number(r["p_astro"]), min(number(r["m1"]), number(r["m2"]))
    if r["run"] not in ("O4b", "O4c") or r["known"] == "True" or r["vetoed"] == "True" or not (p >= 0.5 or p < 0.05):
        continue
    if p < 0.05:
        if light > 3:
            quiet.append(row(r, best))
    elif light != light:
        left_out.append((r["name"], "no template: only the search without templates (cWB) heard it"))
    elif light <= 3:
        left_out.append((r["name"], "the lighter object may be a neutron star"))
    else:
        ours.append(row(r, best))
ours.sort(key=lambda r: r["name"])
matched = []
for r in sorted(ours, key=lambda r: r["chirp_mass"])[1::2][:40]:
    def far(x):
        return (math.log(x["chirp_mass"] / r["chirp_mass"]) / 0.2) ** 2 + ((x["snr"] - r["snr"]) / 0.5) ** 2 + (len(x["detectors"]) != len(r["detectors"]))
    x = min(quiet, key=far)
    quiet.remove(x)
    matched.append(x)
save(signals, ours)
save(noise, sorted(matched, key=lambda r: r["name"]))
print(len(ours), "signals, mergers expected among them:", round(sum(r["p_astro"] for r in ours), 1))
print("left out:", *(f"\n  {a}: {b}" for a, b in left_out))
print(len(matched), "noise signals, mergers expected among them:", round(sum(r["p_astro"] for r in matched), 1))
