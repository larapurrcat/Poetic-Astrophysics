"""Draw by lot which raw recordings our own search listens to, so that nobody chooses.

Usage: python lot.py DAYS SEED OUT.csv
We draw a random moment in LIGO's runs O4b and O4c (April 2024 to November 2025) and take everything from there on in which
Hanford and Livingston were on at the same time for at least ten minutes, until we have DAYS days of it. If the end of
O4c comes first, we go on at the start of O4b. OUT.csv lists the files of public strain that hold it (4096 s each).
"""
import csv, json, sys, urllib.request
import numpy as np

RUNS = {"O4b": (1396796418, 1422118818), "O4c": (1422118818, 1447516818)}          # GPS
SEGMENTS = "https://gwosc.org/timeline/segments/json/{run}_4KHZ_R1/{det}_DATA/{start}/{length}/"
FILE = "https://gwosc.org/archive/data/{run}_4KHZ_R1/{folder}/{site}-{det}_GWOSC_{run}_4KHZ_R1-{start}-4096.hdf5"


def both_on():
    out = []
    for run, (a, b) in RUNS.items():
        h, l = (json.load(urllib.request.urlopen(SEGMENTS.format(run=run, det=d, start=a, length=b - a)))["segments"] for d in ("H1", "L1"))
        out += [(run, max(x[0], y[0]), min(x[1], y[1])) for x in h for y in l if min(x[1], y[1]) - max(x[0], y[0]) >= 600]
    return sorted(out, key=lambda s: s[1])


def main(days, seed, path):
    first, last = RUNS["O4b"][0], RUNS["O4c"][1]
    moment = first + np.random.default_rng(int(seed)).random() * (last - first)
    spans = both_on()
    k = next((i for i, s in enumerate(spans) if s[2] > moment), 0)
    left, files, took = float(days) * 86400, {}, []
    for run, a, b in (spans[k:] + spans[:k]):
        a = max(a, int(moment)) if a < moment < b else a
        b = min(b, a + int(left))
        left -= b - a
        took.append((a, b))
        for t in range(a // 4096 * 4096, b, 4096):
            files.setdefault(t, [run, 0])[1] += min(b, t + 4096) - max(a, t)
        if left < 600:
            break
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["gps_start", "seconds_both_on", "hanford", "livingston"])
        for t, (run, s) in sorted(files.items()):
            w.writerow([t, s] + [FILE.format(run=run, folder=t // 2 ** 20 * 2 ** 20, site=d[0], det=d, start=t) for d in ("H1", "L1")])
    print(f"drawn moment: GPS {moment:.0f}; from {took[0][0]} to {took[-1][1]}: {sum(b - a for a, b in took) / 86400:.2f} days with both on, {len(files)} files per detector")


if __name__ == "__main__":
    main(*sys.argv[1:])
