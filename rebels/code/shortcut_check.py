"""How good is the shortcut? cogwheel does not compare each wave with the recording note by note. It compares it with one reference wave, coarsely, which is hundreds
of times faster. For finished runs of measure.py this draws 24 samples of each answer and compares them the long way, at every note, with the same recording.

A constant difference does no harm (all samples move together), and neither does cogwheel's correction for a noise level that drifts (each detector gets one
factor, fitted here). What is left, in units of ln likelihood, is the error of the shortcut. An error of 1 changes a sample's weight by a factor of 2.7.

It does the same with the samples whose merger comes earliest and latest. cogwheel listens for the merger in a short window, and next to the edge of that window its numbers
go wrong. So if several of these are off, the answer reaches the edge and may go on behind it: measure that one again with a wider WINDOW (measure.py). A single one is no reason to worry.

Usage: python shortcut_check.py JOBS.txt OUT.csv [PART PARTS]     (each line of JOBS.txt: the arguments measure.py was started with; PART of PARTS: every n-th line)
"""
import argparse, csv, json, os, pathlib, sys
import measure as M                                                # before numpy: it limits numpy to one core
import lal
import numpy as np
from cogwheel import waveform

N = 24
EDGES = (0.002, 0.005, 0.01, 0.02, 0.04)                           # the first and last samples to arrive: after these shares of the answer, and before the same shares are left
KEYS = ("m1", "m2", "s1z", "s2z", "s1x_n", "s1y_n", "s2x_n", "s2y_n", "l1", "l2", "iota", "phi_ref", "f_ref", "d_luminosity", "ra", "dec", "psi", "t_geocenter")


def job(line):
    a = argparse.ArgumentParser()
    for name in ("raw", "event", "gps", "mchirp", "out"):
        a.add_argument(name, type=float if name in ("gps", "mchirp") else str)
    a.add_argument("--filter", type=int, default=32); a.add_argument("--offset", type=float, default=0.0)
    a.add_argument("--mute"); a.add_argument("--inject")
    return a.parse_known_args(line.split())[0]


def check(a):
    out = pathlib.Path(a.out)
    r, d = json.load(open(out / "result.json")), np.load(out / "samples.npz")
    low = {**dict.fromkeys("HLV", 20.0), **dict(zip(r["detectors"], r["lowest note (Hz)"]))}
    ev, dets, _ = M.load(a.raw, a.event, a.gps + a.offset, r["detectors"], ",".join(str(low[x]) for x in "HLV"), a.mute, a.filter)
    if a.inject:
        M.hide(ev, json.load(open(a.inject)))
    make = waveform.WaveformGenerator.from_event_data(ev, "IMRPhenomXPHM", lalsimulation_commands=M.LVK)
    w, rng = d["weights"] / d["weights"].sum(), np.random.default_rng(0)
    pick = [*np.searchsorted(np.cumsum(w), (np.arange(N) + rng.random()) / N).clip(0, len(w) - 1)]
    turn = lal.GreenwichMeanSiderealTime(ev.tgps) - d["ra"]
    away = np.array([np.cos(d["dec"]) * np.cos(turn), -np.cos(d["dec"]) * np.sin(turn), np.sin(d["dec"])])          # where in the sky, seen from the turning Earth
    for det in dets:
        arrives = d["t_geocenter"] - lal.cached_detector_by_prefix[det + "1"].location @ away / lal.C_SI
        order = np.argsort(arrives)
        pick += [*order[np.searchsorted(np.cumsum(w[order]), [*EDGES, *(1 - x for x in EDGES)]).clip(0, len(w) - 1)]]
    quick, slow, few = [], [], []
    for n, i in enumerate(pick):
        h = np.zeros_like(ev.strain)
        try:
            h[:, ev.fslice] = make.get_strain_at_detectors(ev.frequencies[ev.fslice], {k: float(d[k][i]) for k in KEYS})
        except RuntimeError:                                       # a wave the recipe cannot follow
            continue
        slow.append(4 * ev.df * (np.sum(ev.blued_strain * h.conj(), 1).real - np.sum(np.abs(h * ev.wht_filter) ** 2, 1) / 2)); quick.append(float(d["lnl"][i])); few.append(n < N)
    quick, slow, few = np.array(quick), np.array(slow), np.array(few)
    good = few & (np.abs(quick - slow @ np.linalg.lstsq(slow, quick, rcond=None)[0]) < 0.1)        # samples next to an edge must not bend the factors
    left = quick - slow @ np.linalg.lstsq(slow[good] if good.sum() > 9 else slow[few], quick[good] if good.sum() > 9 else quick[few], rcond=None)[0]
    return {"run": "/".join(out.parts[-2:]), "event": a.event, "detectors": dets, "error of the shortcut": round(float(left[few].std()), 3), "worst": round(float(np.abs(left[few]).max()), 2),
            "worst among the first and last to arrive": round(float(np.abs(left[~few]).max()), 2),
            "how many of those are off by more than 0.1": int((np.abs(left[~few]) > 0.1).sum()), "of": int((~few).sum()), "raw spread": round(float((quick - slow.sum(1))[few].std()), 3),
            "raw difference": round(float((quick - slow.sum(1))[few].mean()), 2)}


def main(jobs, out, part=0, parts=1):
    lines, rows = [x for x in open(jobs) if x.strip()][int(part)::int(parts)], []
    for a in map(job, lines):
        if (pathlib.Path(a.out) / "result.json").exists():
            rows.append(check(a))
            print(*rows[-1].values(), flush=True)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    main(*sys.argv[1:])
