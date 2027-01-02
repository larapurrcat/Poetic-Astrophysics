"""The false alarm test: how often does an ordinary merger look as backwards as GW241110, just because of noise?

We hide 1,000 ordinary mergers (chi_eff of zero or more) in the very recording that holds GW241110, one every four
seconds, and measure all of them, and GW241110, with the same yardstick (wave_wall.py). They are the hardest ordinary
mergers we could pick: our own measurement of GW241110 (measure.py) lists every binary that could have made the signal,
and we take the ones on that list that do not spin backwards. Same loudness, same masses, wobble and higher notes included.

The score, fixed before the first fake was measured (RULES.md): how much better the best backwards wave fits than the
best ordinary wave, in ln likelihood ("edge"). It does not depend on any starting assumption.

Usage: python false_alarm_test.py RAW_DIR SAMPLES.npz OUT.json FAKES.csv [HOW_MANY] [PART OF_PARTS] [LOUDNESS]
SAMPLES.npz comes from measure.py. PART OF_PARTS splits the work, for example "0 4" to "3 4"; "add" puts the parts together:
       python false_alarm_test.py add OUT.json FAKES.csv PART0.csv PART1.csv ...
LOUDNESS (a second run, not the main one) moves every fake nearer or farther until its signal-to-noise ratio is this number.
       python false_alarm_test.py again FAKES.csv SAMPLES.npz OUT_DIR [HOW_MANY]
writes the fakes with the largest edges down for measure.py, to measure them the slow way too: OUT_DIR/*.json for --inject, and one
line with chirp mass and offset for each.
"""
import csv, json, os, sys
from wave_wall import F, SECONDS, Recording, Wall, pairs_like          # before numpy: it limits numpy to one core, which is much faster here
import numpy as np

EVENT, GPS, LOWEST = "GW241110_124123", 1415277701.6666, {"H": 20, "L": 30}
FIELDS = ["seconds from GW241110", "true chi_eff", "true q", "loudness", "edge", "backwards at all", "clearly backwards", "chi_eff low", "chi_eff middle", "chi_eff high"]


def moments(n):
    """One moment every four seconds, at least 16 s from GW241110 and 20 s from the ends of the recording."""
    t = np.arange(-2024, 2025, 4.0) + 2.0
    t = t[(abs(t) >= 16) & (abs(t) < 2020)]
    return t[np.linspace(0, len(t) - 1, n).round().astype(int)]


class Hider:
    """Turns line I of an answer of measure.py into the wave our detectors would have recorded."""

    def __init__(self, rec, s):
        from cogwheel import waveform
        from measure import LVK
        self.rec, self.s, self.on = rec, s, F >= 19
        self.make = waveform.WaveformGenerator(tuple(rec.dets), GPS, 0.0, "IMRPhenomXPHM", lalsimulation_commands=LVK)
        self.names = ["m1", "m2", "s1x_n", "s1y_n", "s1z", "s2x_n", "s2y_n", "s2z", "l1", "l2", "d_luminosity", "iota", "phi_ref", "f_ref", "ra", "dec", "psi"]

    def __call__(self, i, loudness=None):
        h = np.zeros((len(self.rec.dets), len(F)), complex)
        h[:, self.on] = self.make.get_strain_at_detectors(F[self.on], {**{x: float(self.s[x][i]) for x in self.names}, "t_geocenter": 0.0})
        h = self.rec.add(h)
        return h * float(loudness) / np.sqrt(4 / SECONDS * np.sum(np.abs(h) ** 2)) if loudness else h


def row(when, chi, q, a):
    return dict(zip(FIELDS, [round(float(x), 5) for x in (when, chi, q, a["loudness"], a["edge"], a["backwards at all"], a["clearly backwards"], *a["chi_eff"])]))


def total(real, rows):
    n = len(rows)
    k = {s: sum(float(r[s]) >= real[s] for r in rows) for s in ("edge", "backwards at all", "clearly backwards")}
    return {"GW241110": real, "ordinary mergers hidden": n, "as backwards as GW241110": k,
            "chance of a false alarm this strong, one merger": round((k["edge"] + 1) / (n + 1), 5)}


def main(raw, samples, out, table, n=1000, part=0, parts=1, loudness=None):
    n, part, parts = int(n), int(part), int(parts)
    s = {k: v for k, v in np.load(samples).items()}
    rec = Recording(raw, EVENT, "HL", LOWEST)
    best = int(np.nanargmax(s["lnl"]))
    ref = dict(mchirp=float(s["mchirp"][best]), q=float(s["q"][best]), s1z=float(s["s1z"][best]), s2z=float(s["s2z"][best]))
    rng = np.random.default_rng(1110)
    wall = Wall(rec, *pairs_like(rec, ref, 10.5, rng, n=9000, width=0.16))
    print(len(wall.q), "waves on the wall,", wall.rank, "building blocks, at most", f"{wall.missing:.2%}", "of a wave lost", flush=True)
    real = wall.answer(wall.fit(rec.cut(GPS)))
    print("GW241110", json.dumps(real), flush=True)

    ok = s["chi_eff"] >= 0
    pick = rng.choice(np.flatnonzero(ok), n, p=s["weights"][ok] / s["weights"][ok].sum())
    hide, rows = Hider(rec, s), []
    for k, when in list(enumerate(moments(n)))[part::parts]:
        i = pick[k]
        a = wall.answer(wall.fit(rec.cut(GPS + when) + hide(i, loudness)))
        rows.append(row(when, s["chi_eff"][i], s["q"][i], a))
        if len(rows) % 50 == 0:
            print(len(rows), sum(r["edge"] >= real["edge"] for r in rows), flush=True)
    with open(table, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS); w.writeheader(); w.writerows(rows)
    json.dump(total(real, rows), open(out, "w"), indent=1)
    print(json.dumps(total(real, rows)))


def add(out, table, *parts):
    rows = sorted((r for p in parts for r in csv.DictReader(open(p))), key=lambda r: float(r[FIELDS[0]]))
    with open(table, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS); w.writeheader(); w.writerows(rows)
    real = json.load(open(parts[0].replace(".csv", ".json")))["GW241110"]
    json.dump(total(real, rows), open(out, "w"), indent=1)
    print(json.dumps(total(real, rows), indent=1))


def again(table, samples, out, n="10"):
    s = np.load(samples)
    rows = sorted(csv.DictReader(open(table)), key=lambda r: -float(r["edge"]))[:int(n)]
    for k, r in enumerate(rows):
        i = int(np.argmin(abs(s["chi_eff"] - float(r["true chi_eff"])) + abs(s["q"] - float(r["true q"]))))
        when = float(r["seconds from GW241110"])
        truth = {x: float(s[x][i]) for x in ["m1", "m2", "s1z", "s2z", "s1x_n", "s1y_n", "s2x_n", "s2y_n", "d_luminosity", "iota", "phi_ref", "psi", "ra", "dec", "f_ref", "l1", "l2"]}
        truth["ra"] = (truth["ra"] + 2 * np.pi * when / 86164.0905) % (2 * np.pi)       # the sky turns between GW241110 and the fake
        json.dump(truth, open(os.path.join(out, f"{k:02d}.json"), "w"), indent=1)
        print(f"{k:02d}", round(float(s["mchirp"][i]), 1), when)


if __name__ == "__main__":
    {"add": add, "again": again}[sys.argv[1]](*sys.argv[2:]) if sys.argv[1] in ("add", "again") else main(*sys.argv[1:])
