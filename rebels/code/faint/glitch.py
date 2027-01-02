"""The glitch check of glitch_check.py for a faint signal, with the best fit of our own measurement as the chirp.

Usage: python glitch.py RAW_DIR OUT.json EVENT=GPS=RUN_DIR [EVENT=GPS=RUN_DIR ...]
RAW_DIR: the recordings that measure.py used. RUN_DIR: what measure.py wrote for this signal (samples.npz).
"""
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import measure as M                                                # before numpy: it limits numpy to one core
import glitch_check as G
import lal
import numpy as np
from cogwheel import waveform
from gwpy.timeseries import TimeSeries

AROUND = 64                                                        # seconds of recording on either side


def fit(run, gps):
    """The best-fitting binary of a run, in the words that both programs use."""
    d = np.load(os.path.join(run, "samples.npz"))
    i = int(d["lnl"].argmax())
    p = {k: float(d[k][i]) for k in d.files if d[k].ndim == 1}
    return {**p, "mass_1": p["m1"], "mass_2": p["m2"], "geocent_time": gps + p["t_geocenter"]}


def recording(path, det, gps):
    """The unbroken stretch of recording around the signal."""
    ts = TimeSeries.read(path, format="hdf5")
    t0, x = float(ts.t0.value), np.asarray(ts.value, float)
    here, gaps = int((gps - t0) * G.FS), np.flatnonzero(~np.isfinite(x))
    a = max([0, here - AROUND * G.FS, *(gaps[gaps < here] + 1)])
    b = min([len(x), here + AROUND * G.FS, *gaps[gaps > here]])
    return t0 + a / G.FS, x[a:b]


def template(p, det, n):
    """What the best fit does in this detector: strain with the merger at time zero, and when it arrives."""
    f = np.fft.rfftfreq(n, 1 / G.FS)
    on = (f >= 10) & (f <= G.F_HIGH)
    make = waveform.WaveformGenerator(det[0], p["geocent_time"], 0.0, "IMRPhenomXPHM", lalsimulation_commands=M.LVK)
    h = np.zeros(len(f), complex)
    wait = lal.TimeDelayFromEarthCenter(lal.cached_detector_by_prefix[det].location, p["ra"], p["dec"], p["geocent_time"])
    h[on] = make.get_strain_at_detectors(f[on], {**p, "t_geocenter": -wait})[0]
    return f, h, p["geocent_time"] + wait


def main(raw, out, *jobs):
    res = {}
    for job in jobs:
        event, gps, run = job.split("=")
        p, folder = fit(run, float(gps)), os.path.join(raw, event)
        G.best_sample, G.template = (lambda *_: p), template
        G.load = lambda path, det: recording(os.path.join(folder, f"{det[0]}_{event}.hdf5"), det, float(gps))
        for det in ("H1", "L1", "V1"):
            if not os.path.exists(os.path.join(folder, f"{det[0]}_{event}.hdf5")):
                continue
            _, _, s, _ = G.analyse("", event, folder, det)
            res.setdefault(event, {})[det] = s
            print(event, det, "loudness %.1f, chi2 %.2f, loudest leftover %.1f (as loud in %.0f%% of quiet stretches), shift %.1f ms" % (
                s["snr"], s["chisq"], s["leftover loudness"], 100 * s["leftover p"], s["timing shift ms"]),
                "blips within 8 s:", [(b["t_s"], b["hz"], b["loudness"]) for b in s["blips within 8 s"][:3]], flush=True)
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
