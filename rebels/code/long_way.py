"""The long way round, for runs whose shortcut was too rough (shortcut_check.py says more than 0.1) although nothing sits at the edge of the window (window_edge.py).

Takes 400 samples of the answer, compares each with the recording at every single note, and lets it count by that fit instead of the quick one. If both chances
(backwards and clearly backwards) stay within 2 points, the quick answer stays. If not, the signal has to be measured again.

Usage: python long_way.py JOBS.txt OUT.csv [SAMPLES]     (each line of JOBS.txt: the arguments measure.py was started with)
"""
import csv, json, pathlib, sys
import shortcut_check as S                                         # before numpy: it limits numpy to one core
import numpy as np
from cogwheel import waveform


def again(line, n):
    a = S.job(line)
    out = pathlib.Path(a.out)
    r, d = json.load(open(out / "result.json")), dict(np.load(out / "samples.npz"))
    low = {**dict.fromkeys("HLV", 20.0), **dict(zip(r["detectors"], r["lowest note (Hz)"]))}
    ev, _, _ = S.M.load(a.raw, a.event, a.gps + a.offset, r["detectors"], ",".join(str(low[x]) for x in "HLV"), a.mute, a.filter)
    if a.inject:
        S.M.hide(ev, json.load(open(a.inject)))
    make, w = waveform.WaveformGenerator.from_event_data(ev, "IMRPhenomXPHM", lalsimulation_commands=S.M.LVK), d["weights"] / d["weights"].sum()
    pick, slow, keep = np.searchsorted(np.cumsum(w), (np.arange(n) + np.random.default_rng(0).random()) / n).clip(0, len(w) - 1), {}, []
    for i in np.unique(pick):
        h = np.zeros_like(ev.strain)
        try:
            h[:, ev.fslice] = make.get_strain_at_detectors(ev.frequencies[ev.fslice], {k: float(d[k][i]) for k in S.KEYS})
        except RuntimeError:                                       # a wave the recipe cannot follow
            continue
        slow[i] = 4 * ev.df * (np.sum(ev.blued_strain * h.conj(), 1).real - np.sum(np.abs(h * ev.wht_filter) ** 2, 1) / 2)
    pick = np.array([i for i in pick if i in slow])
    long, quick = np.array([slow[i] for i in pick]), d["lnl"][pick]
    factor = np.ones(long.shape[1])                                # cogwheel corrects each detector for a noise level that drifts. We fit those factors, and leave out what is far off
    for limit in (np.inf, 1.0, 0.5, 0.3):
        good = np.abs(quick - long @ factor - np.median(quick - long @ factor)) < limit
        factor = np.linalg.lstsq(long[good], quick[good], rcond=None)[0]
    off = quick - long @ factor
    v, chi = np.exp(-off - (-off).max()), d["chi_eff"][pick]
    v /= v.sum()
    o = np.argsort(chi)
    return {"run": "/".join(out.parts[-2:]), "event": a.event, "samples": len(pick), "error of the shortcut": round(float(off.std()), 3),
            "backwards, quick": round(float((chi < 0).mean()), 3), "clearly, quick": round(float((chi < -0.1).mean()), 3),
            "backwards, the long way": round(float(v[chi < 0].sum()), 3), "clearly, the long way": round(float(v[chi < -0.1].sum()), 3),
            **{f"chi_eff {k}, the long way": round(float(np.interp(p, np.cumsum(v[o]), chi[o])), 3) for k, p in (("low", 0.05), ("middle", 0.5), ("high", 0.95))},
            "still worth": round(float(1 / (v ** 2).sum()))}


def main(jobs, out, n="400"):
    rows = []
    for line in filter(str.strip, open(jobs)):
        rows.append(again(line, int(n)))
        print(*rows[-1].values(), flush=True)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    main(*sys.argv[1:])
