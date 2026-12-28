"""Does the edge of the listening window bend an answer? For runs that shortcut_check.py has marked.

cogwheel looks for the merger in a window around the moment its reference wave picks (WINDOW in measure.py), and in the last few milliseconds of that window its numbers go wrong.
A strong signal whose best answers sit there needs a wider window. But a signal that is hardly there at all has no clear moment: its answers fill every window from edge to edge,
however wide. For such a run it is enough to cut the edges away. Every sample whose merger comes within 10 ms of an edge, in any detector, is dropped, and what is left is exact
for a slightly shorter window. If the answer stays the same, the edges never mattered.

Usage: python window_edge.py JOBS.txt OUT.csv     (each line of JOBS.txt: the arguments measure.py was started with)
"""
import csv, json, os, pathlib, sys
import shortcut_check as S                                         # before numpy: it limits numpy to one core
import numpy as np
from cogwheel import gw_utils

M, NEAR = S.M, 0.010                                               # seconds
SHAPE = ("m1", "m2", "s1z", "s2z", "s1x_n", "s1y_n", "s2x_n", "s2y_n", "l1", "l2", "iota", "f_ref")


def distance_to_edge(line):
    """For every sample of a run: how far (s) its merger stays from the nearest edge of the window."""
    a = S.job(line)
    out = pathlib.Path(a.out)
    r, d = json.load(open(out / "result.json")), np.load(out / "samples.npz")
    low = {**dict.fromkeys("HLV", 20.0), **dict(zip(r["detectors"], r["lowest note (Hz)"]))}
    ev, _, _ = M.load(a.raw, a.event, a.gps + a.offset, r["detectors"], ",".join(str(low[x]) for x in "HLV"), a.mute, a.filter)
    if a.inject:
        M.hide(ev, json.load(open(a.inject)))
    words = line.split()
    np.random.seed(int(words[words.index("--seed") + 1]) if "--seed" in words else 1)            # the same dice, so the same reference wave
    like, far = M.set_up(ev, a.mchirp).likelihood, np.full(len(d["weights"]), np.nan)
    for i in range(len(far)):
        p = {k: float(d[k][i]) for k in S.KEYS}
        try:
            shift = like._get_dh_hh_timeshift({k: p[k] for k in SHAPE})[2]
        except (RuntimeError, AssertionError):                     # a wave the recipe cannot follow, or one too low to hear
            continue
        arrives = p["t_geocenter"] + np.ravel([gw_utils.time_delay_from_geocenter(x, p["ra"], p["dec"], ev.tgps) for x in ev.detector_names])
        far[i] = min((arrives - like._times[0] + shift).min(), (like._times[-1] - shift - arrives).min())
    return a, r, d, far


def answer(d, w):
    order = np.argsort(d["chi_eff"])
    x = d["chi_eff"][order]
    return [*np.interp([0.05, 0.5, 0.95], (np.cumsum(w[order]) - w[order] / 2) / w.sum(), x), w[d["chi_eff"] < 0].sum() / w.sum(), w[d["chi_eff"] < -0.1].sum() / w.sum()]


def main(jobs, out):
    rows = []
    for line in filter(str.strip, open(jobs)):
        a, r, d, far = distance_to_edge(line)
        w = d["weights"] / d["weights"].sum()
        near = far < NEAR
        full, inner = answer(d, w), answer(d, np.where(near, 0, w)) if w[~near].sum() > 0.01 else [np.nan] * 5
        rows.append({"run": "/".join(pathlib.Path(a.out).parts[-2:]), "event": a.event, "ln evidence": r["ln evidence"], "share of the answer next to an edge": round(float(w[near].sum()), 3),
                     **{f"{k}, {what}": round(float(x), 3) for what, v in (("all", full), ("without the edges", inner))
                        for k, x in zip(("chi_eff low", "chi_eff", "chi_eff high", "backwards", "clearly"), v)}})
        print(*rows[-1].values(), flush=True)
    with open(out, "w", newline="") as f:
        t = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        t.writeheader(); t.writerows(rows)


if __name__ == "__main__":
    main(*sys.argv[1:3])
