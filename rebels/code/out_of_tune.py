"""Two more attacks on our own answers: somebody else's noise curve, and detectors that are slightly out of tune.

LVK publishes the noise curves it used, and how far off the tuning (calibration) of each detector may have been: about 1% in
loudness and 1 degree in phase. We take equal-weight samples of our own answer and weigh them again
  - with LVK's noise curves in place of ours;
  - with TUNINGS random mistunings of that size, a smooth curve for each detector. Added up, they give our answer with the
    uncertainty of the tuning included.

Usage: python out_of_tune.py fetch URL LVK.npz                       URL: LVK's combined_PEDataRelease file of the event (Zenodo)
       python out_of_tune.py test RAW_DIR RUN_DIR GPS CHIRP_MASS LVK.npz OUT.json [HOW_MANY [TUNINGS [ISLAND]]]
RUN_DIR is what measure.py wrote (the same detectors and lowest notes are used). HOW_MANY samples (1500), TUNINGS mistunings (12, or 0 for the noise
curves alone). With ISLAND (suns, as heard on Earth) we also say how much of the answer lies above that chirp mass.
"""
import json, os, pathlib, sys

KNOTS = 10                                               # points where each made-up tuning curve is free to move
BANDS = (20, 30, 40, 60, 100, 200, 400)                  # where we compare the two noise curves (Hz)


def fetch(url, out):
    import fsspec, h5py, numpy as np
    with fsspec.filesystem("https", block_size=2 ** 18).open(url, "rb", cache_type="blockcache") as fh, h5py.File(fh, "r") as f:
        run = next(f[k] for k in f if "XPHM" in k and "psds" in f[k] and "calibration_envelope" in f[k])
        got = {f"{name}_{det[0]}": np.asarray(run[group][det][()], float) for name, group in (("noise", "psds"), ("tuning", "calibration_envelope")) for det in run[group]}
    np.savez_compressed(out, **got)
    print({k: v.shape for k, v in got.items()})


def test(raw, run, gps, mchirp, lvk, out, how_many="1500", tunings="12", island=None):
    import measure as M                                   # before numpy: it limits numpy to one core
    import numpy as np, pandas as pd
    from cogwheel.data import highpass_filter
    from scipy.interpolate import CubicSpline
    run, n, rng = pathlib.Path(run), int(how_many), np.random.default_rng(3)
    first, d, lvk = json.load(open(run / "result.json")), dict(np.load(run / "samples.npz")), np.load(lvk)
    w = d["weights"] / d["weights"].sum()
    i = np.searchsorted(np.cumsum(w), (np.arange(n) + rng.random()) / n).clip(0, len(w) - 1)
    i, times = np.unique(i, return_counts=True)
    low = first["lowest note (Hz)"]
    ev, dets, _ = M.load(raw, first["event"], float(gps), first["detectors"], ",".join(str(dict(zip(first["detectors"], low)).get(x, 20)) for x in "HLV"))
    post = M.set_up(ev, float(mchirp))
    like, f = post.likelihood, ev.frequencies
    samples = pd.DataFrame({k: d[k][i] for k in post.prior.standard_params}).to_dict("records")
    ours, strain = ev.wht_filter.copy(), ev.strain.copy()

    def weigh(filter_, strain_):
        ev.wht_filter = filter_
        ev._set_strain(strain_)
        like._set_summary()
        return np.array([like.lnlike_and_metadata(s)[0] for s in samples])

    def look(lnl):
        """lnl: one row per version of the recording. Each row counts by how well it explains the recording."""
        x = np.exp(lnl - base - (lnl - base).max()).mean(0) * times
        s = M.summary(d["chi_eff"][i], d["q"][i], x)
        there = {f"chirp mass above {island} suns": round(float(x[d["mchirp"][i] > float(island)].sum() / x.sum()), 4)} if island else {}
        return {**{k: s[k] for k in ("chi_eff 5, 50, 95%", "backwards at all", "clearly backwards", "independent samples")}, **there}
    base = d["lnl_marginalized"][i]                       # the fits our answer was made with
    again = weigh(ours, strain)
    res = {"samples": n, "ours": look(again[None]), "scatter of our own fits when repeated (ln)": round(float(np.std(again - base)), 3)}
    theirs = np.array([highpass_filter(f, lo) / np.sqrt(np.interp(f, *lvk["noise_" + x].T)) for x, lo in zip(dets, low)])
    res["our noise level over LVK's"] = {f"{a}-{b} Hz": {x: round(float(np.median((theirs[k] / ours[k])[(f >= a) & (f < b) & (ours[k] > 0)])), 2)
                                                          for k, x in enumerate(dets) if low[k] <= a} for a, b in zip(BANDS, BANDS[1:])}
    res["with LVK's noise curves"] = look(weigh(theirs, strain)[None])
    print(json.dumps(res, indent=1), flush=True)
    rows = []
    for _ in range(int(tunings)):
        c = []
        for x, lo in zip(dets, low):
            t = lvk["tuning_" + x]                         # frequency; middle, -1 sigma and +1 sigma of loudness and phase
            knots = np.geomspace(max(lo, t[0, 0]), 1000, KNOTS)
            at = lambda k: np.interp(knots, t[:, 0], t[:, k])
            loud, phase = (at(m) + rng.standard_normal(KNOTS) * (at(m + 4) - at(m + 2)) / 2 for m in (1, 2))
            g = np.log(np.clip(f, knots[0], knots[-1]))
            c.append(CubicSpline(np.log(knots), loud)(g) * np.exp(1j * CubicSpline(np.log(knots), phase)(g)))
        c = np.array(c)
        rows.append(weigh(ours * np.abs(c), strain / c))   # the recording and its noise, put back in tune
        print(len(rows), look(rows[-1][None]), flush=True)
    if rows:
        res["with the tuning uncertainty"] = look(np.array(rows))
        res["range of the single mistunings, backwards at all"] = [float(f([look(r[None])["backwards at all"] for r in rows])) for f in (min, max)]
        print(json.dumps(res, indent=1))
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    {"fetch": fetch, "test": test}[sys.argv[1]](*sys.argv[2:])
