"""If we mute the lowest notes (20-30 Hz) of one detector, is the rebel still a rebel?

Low frequencies are where slow rumbles hide, and LVK already ignored 20-30 Hz in Livingston for two of our
seven. Here every posterior sample's likelihood has that stretch taken out (importance re-weighting), and the
wrong-way odds are read off again. It re-uses LVK's samples, so it is a stress test, not a new analysis.

Usage: python mute_test.py SAMPLES_DIR OUT.json EVENT=STRAIN_DIR [EVENT=STRAIN_DIR ...]
"""
import json, os, sys, warnings
warnings.filterwarnings("ignore")
from concurrent.futures import ProcessPoolExecutor
import bilby, lal, numpy as np
import lalsimulation as lalsim
from scipy.signal.windows import tukey
from glitch_check import F_LOW, FS, KEYS, load, median_psd

bilby.core.utils.logger.setLevel("ERROR")
CUT, N_SAMPLES = 30.0, 5000
DURATION = {"GW241110_124123": 16, "GW230723_101834": 16, "GW250818_020858": 16}      # LVK's settings; others 8 s


def band_lnl(args):
    """ln-likelihood that each sample earns from 20-30 Hz in every detector: shape (n_samples, n_det)."""
    rows, dets, duration = args
    freqs = np.arange(0, 40 + 1e-9, 1 / duration)
    ifos = {d["det"]: bilby.gw.detector.get_empty_interferometer(d["det"]) for d in dets}
    out = np.zeros((len(rows), len(dets)))
    for i, p in enumerate(rows):
        extra = lal.CreateDict()
        lalsim.SimInspiralWaveformParamsInsertPhenomXPrecVersion(extra, 320)
        h = bilby.gw.source.lal_binary_black_hole(
            freqs, **{k: p[k] for k in KEYS if k not in ("psi", "geocent_time", "ra", "dec")},
            waveform_approximant="IMRPhenomXPHM", reference_frequency=20.0, minimum_frequency=13.33,
            maximum_frequency=40.0, waveform_dictionary=extra)
        for j, d in enumerate(dets):
            ifo, k = ifos[d["det"]], d["band"]
            dt = p["geocent_time"] + ifo.time_delay_from_geocenter(p["ra"], p["dec"], p["geocent_time"]) - d["start"]
            s = sum(h[m][k] * ifo.antenna_response(p["ra"], p["dec"], p["geocent_time"], p["psi"], m) for m in h)
            s = s * np.exp(-2j * np.pi * freqs[k] * dt)
            out[i, j] = 4 / duration * np.sum((np.conj(s) * d["data"] - 0.5 * np.abs(s) ** 2).real / d["psd"])
    return out


def main():
    samples_dir, out = sys.argv[1:3]
    res = {}
    with ProcessPoolExecutor(4) as ex:
        for ev, sdir in (a.split("=") for a in sys.argv[3:]):
            z = np.load(os.path.join(samples_dir, ev + ".npz"), allow_pickle=True)
            idx = np.random.default_rng(7).permutation(len(z["chi_eff"]))[:N_SAMPLES]
            rows = [{k: float(z[k][i]) for k in KEYS} for i in idx]
            chi, duration = z["chi_eff"][idx], DURATION.get(ev, 8)
            trig, dets = float(np.median(z["geocent_time"])), []
            for det in ("H1", "L1"):
                if F_LOW.get((ev, det), 20) >= CUT:
                    continue                                             # LVK muted these notes already
                t0, x = load(os.path.join(sdir, det + ".hdf5"), det)
                start = trig + 2 - duration
                i0 = int(round((start - t0) * FS))
                seg = x[i0:i0 + duration * FS]
                f = np.fft.rfftfreq(len(seg), 1 / FS)
                pf, psd, _ = median_psd(x, t0, (start, start + duration))
                grid = np.arange(0, 40 + 1e-9, 1 / duration)
                k = (grid >= 20) & (grid < CUT)
                d = (np.fft.rfft(seg * tukey(len(seg), 0.8 / duration)) / FS)[:len(grid)][k]
                dets.append(dict(det=det, start=t0 + i0 / FS, band=k, data=d, psd=np.interp(grid[k], pf, psd)))
            parts = ex.map(band_lnl, [(rows[a::8], dets, duration) for a in range(8)])
            lnl = np.empty((len(rows), len(dets)))
            for a, part in enumerate(parts):
                lnl[a::8] = part
            res[ev] = {"as published": {"p_neg": float(np.mean(chi < 0)), "median": float(np.median(chi))}}
            for name, col in [(d["det"], [j]) for j, d in enumerate(dets)] + ([("both", [0, 1])] if len(dets) > 1 else []):
                w = -lnl[:, col].sum(1)
                w = np.exp(w - w.max())
                w /= w.sum()
                o = np.argsort(chi)
                res[ev][f"20-30 Hz muted in {name}"] = {
                    "p_neg": float(w[chi < 0].sum()), "p_below_-0.1": float(w[chi < -0.1].sum()),
                    "median": float(np.interp(0.5, np.cumsum(w[o]), chi[o])), "effective samples": int(1 / np.sum(w ** 2)),
                    "typical lnL in band": round(float(np.median(lnl[:, col].sum(1))), 2)}
            print(ev, json.dumps(res[ev]), flush=True)
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
