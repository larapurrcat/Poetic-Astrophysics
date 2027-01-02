"""Is it the black holes, or is it a glitch? Three checks on the raw detector data for each rebel.

For every detector that was recording:
  1. neighbours : loudest blips within 8 s of the merger that are NOT the chirp, against the chirp.
  2. bands      : Allen's chi-squared. The best-fit chirp is cut into 16 frequency bands that should each
                  carry 1/16 of the signal; a glitch puts its power in the wrong bands. Expect about 1.
  3. leftover   : subtract the best-fit chirp and look for anything loud hiding underneath it, compared with
                  every equally long quiet stretch of the same recording.
(What LVK itself did to the data is read separately by pe_config.py.)

The template is the highest-likelihood IMRPhenomXPHM-SpinTaylor posterior sample; only its arrival time,
phase and loudness are re-fitted in each detector.

Usage: python glitch_check.py SAMPLES_DIR OUT_DIR EVENT=STRAIN_DIR [EVENT=STRAIN_DIR ...]
"""
import json, os, sys, warnings
warnings.filterwarnings("ignore")
from concurrent.futures import ProcessPoolExecutor
import lal, numpy as np
import lalsimulation as lalsim
from gwpy.timeseries import TimeSeries
from scipy.signal.windows import hann, tukey

FS, F_HIGH, N_BANDS, SEG, POST = 4096, 1024.0, 16, 16, 4
# lowest frequency used in each detector: LVK's own settings (pe_config.py)
F_LOW = {("GW241110_124123", "L1"): 30.0, ("GW241127_061008", "L1"): 30.0}
KEYS = ["mass_1", "mass_2", "a_1", "a_2", "tilt_1", "tilt_2", "phi_12", "phi_jl", "luminosity_distance",
        "theta_jn", "psi", "phase", "geocent_time", "ra", "dec"]


def load(path, det):
    ts = TimeSeries.read(path, format="hdf5", path=f"{det}:GWOSC-4KHZ_R1_STRAIN")
    return ts.t0.value, np.asarray(ts.value, float)


def best_sample(samples_dir, event):
    z = np.load(os.path.join(samples_dir, event + ".npz"), allow_pickle=True)
    i = int(np.nanargmax(z["log_likelihood"]))
    return {k: float(z[k][i]) for k in KEYS}


def median_psd(x, t0, skip, seg=4):
    """Median-average power spectrum of everything outside the skipped stretch (one glitch cannot bend it)."""
    n, win = seg * FS, hann(seg * FS, sym=False)
    norm = 2 / (FS * np.sum(win ** 2))
    P = []
    for s in range(0, len(x) - n + 1, n // 2):
        a = t0 + s / FS
        if a + seg <= skip[0] or a >= skip[1]:
            seg_x = x[s:s + n]
            P.append(norm * np.abs(np.fft.rfft((seg_x - seg_x.mean()) * win)) ** 2)
    k = len(P)
    bias = sum((-1) ** (i + 1) / i for i in range(1, (k if k % 2 else k - 1) + 1))  # median of k chi2(2) draws
    return np.fft.rfftfreq(n, 1 / FS), np.median(P, axis=0) / bias, k


def template(p, det, n):
    """Strain (frequency domain) the best-fit binary makes in this detector, and its predicted arrival time."""
    import bilby
    bilby.core.utils.logger.setLevel("ERROR")
    extra = lal.CreateDict()
    lalsim.SimInspiralWaveformParamsInsertPhenomXPrecVersion(extra, 320)          # SpinTaylor, as LVK used
    freqs = np.fft.rfftfreq(n, 1 / FS)
    h = bilby.gw.source.lal_binary_black_hole(
        freqs, **{k: p[k] for k in KEYS if k not in ("psi", "geocent_time", "ra", "dec")},
        waveform_approximant="IMRPhenomXPHM", reference_frequency=20.0, minimum_frequency=13.33,
        maximum_frequency=1792.0, waveform_dictionary=extra)
    ifo = bilby.gw.detector.get_empty_interferometer(det)
    sig = sum(h[m] * ifo.antenna_response(p["ra"], p["dec"], p["geocent_time"], p["psi"], m) for m in h)
    return freqs, sig, p["geocent_time"] + ifo.time_delay_from_geocenter(p["ra"], p["dec"], p["geocent_time"])


def q_energy(white, f0s, q):
    """Energy in constant-Q tiles against time; pure Gaussian noise averages 1. shape (len(f0s), n)."""
    n = len(white)
    W, f = np.fft.fft(white), np.fft.fftfreq(n, 1 / FS)
    out = np.empty((len(f0s), n), np.float32)
    for i, f0 in enumerate(f0s):
        s = f0 / q * np.sqrt(0.5)                      # Gaussian bandwidth of a Q tile
        g = np.exp(-0.25 * ((f - f0) / s) ** 2)
        g[f <= 0] = 0
        e = np.abs(np.fft.ifft(W * g)) ** 2
        out[i] = e / (np.sum(g ** 2) / n)
    return out


def chirp_track(p, t):
    """Leading-order chirp frequency (detector frame) t seconds before merger."""
    mc = (p["mass_1"] * p["mass_2"]) ** 0.6 / (p["mass_1"] + p["mass_2"]) ** 0.2 * lal.MTSUN_SI
    return (5 / (256 * np.maximum(t, 1e-4))) ** 0.375 * mc ** (-0.625) / np.pi


def seconds_in_band(p, f):
    mc = (p["mass_1"] * p["mass_2"]) ** 0.6 / (p["mass_1"] + p["mass_2"]) ** 0.2 * lal.MTSUN_SI
    return 5 / 256 * (np.pi * f) ** (-8 / 3) * mc ** (-5 / 3)


def analyse(samples_dir, event, sdir, det):
    p = best_sample(samples_dir, event)
    t0, x = load(os.path.join(sdir, det + ".hdf5"), det)
    if not np.all(np.isfinite(x)):
        return event, det, {"note": "gaps in the recording"}, None
    f_low = F_LOW.get((event, det), 20.0)
    s0 = np.floor(p["geocent_time"]) - (SEG - POST)
    pf, psd, k = median_psd(x, t0, (s0, s0 + SEG))
    n_all = len(x)
    freqs = np.fft.rfftfreq(n_all, 1 / FS)
    S = np.interp(freqs, pf, psd)
    band = (freqs >= f_low) & (freqs <= F_HIGH)
    d = np.fft.rfft(x * tukey(n_all, 0.02)) / FS
    _, h, t_arr = template(p, det, n_all)
    h = np.nan_to_num(h) * np.exp(-2j * np.pi * freqs * (t_arr - t0))
    df = freqs[1]
    hh = 4 * df * np.sum((np.abs(h) ** 2 / S)[band])
    cross = np.where(band, 4 * np.conj(h) * d / S, 0)

    def snr_series(c):
        full = np.zeros(n_all, complex)
        full[:len(freqs)] = c
        return np.fft.ifft(full) * FS / np.sqrt(hh)

    z = snr_series(cross)
    lag = np.fft.fftfreq(n_all, 1 / n_all) / FS
    near = np.flatnonzero(np.abs(lag) <= 0.02)
    j = near[np.argmax(np.abs(z[near]))]
    rho, tau = z[j], lag[j]
    # 2. does every frequency band carry its share?
    cum = np.cumsum(np.where(band, np.abs(h) ** 2 / S, 0))
    cuts = np.searchsorted(cum / cum[-1], np.arange(1, N_BANDS) / N_BANDS)
    phase = np.exp(2j * np.pi * freqs * tau)
    parts = np.array([df * c.sum() for c in np.split(cross * phase, cuts)]) / np.sqrt(hh)
    chisq = N_BANDS * np.sum(np.abs(parts - rho / N_BANDS) ** 2) / (2 * N_BANDS - 2)
    # 3. subtract the chirp and whiten
    model = h * np.conj(phase) * rho / np.sqrt(hh)
    wfac = np.where((freqs >= 15) & (freqs <= F_HIGH), 1 / np.sqrt(S * FS / 2), 0)
    white = lambda y: np.fft.irfft(y * FS * wfac, n=n_all)
    w_data, w_model = white(d), white(model)
    w_res = w_data - w_model
    t = t0 + np.arange(n_all) / FS - (t_arr + tau)

    f0s = np.geomspace(f_low * 1.1, 512, 48)
    on = seconds_in_band(p, f_low)
    stats, best = {}, {}
    for name, w in (("data", w_data), ("residual", w_res)):
        E = np.max([q_energy(w, f0s, q) for q in (5.6, 11.0, 22.0)], axis=0)
        E = E / (np.median(E[:, np.abs(t) > 6], axis=1, keepdims=True) / np.median(E[:, np.abs(t) > 6]))
        best[name] = E
    E, R = best["data"], best["residual"]
    loud = lambda e: float(np.sqrt(2 * e))                       # tile energy -> SNR-like loudness
    chirp_win = (t > -0.25) & (t < 0.05)
    stats["chirp loudness"] = loud(E[:, chirp_win].max())
    # 1. neighbours: peaks of the leftover within 8 s, 0.3 s apart
    prof = R.max(0)
    order = np.flatnonzero(np.abs(t) < 8)
    order = order[np.argsort(prof[order])[::-1]]
    found = []
    for i in order[:200000]:
        if all(abs(t[i] - a["t_s"]) > 0.3 for a in found):
            found.append({"t_s": round(float(t[i]), 3), "hz": round(float(f0s[R[:, i].argmax()]), 1),
                          "loudness": round(loud(prof[i]), 2)})
        if len(found) == 5:
            break
    stats["blips within 8 s"] = found
    # 3. loudest leftover while the chirp is sounding, against equally long quiet stretches
    span = on + 0.1
    use = (t > -on) & (t < 0.1)
    peak = prof[use].max()
    i_pk = np.flatnonzero(use)[prof[use].argmax()]
    step = int(max(span, 0.25) * FS)
    ref = [prof[a:a + int(span * FS)].max() for a in range(int(1 * FS), n_all - int((span + 1) * FS), max(step // 2, 512))
           if t[a] > 0.5 or t[a + int(span * FS)] < -on - 0.2]
    stats.update({
        "snr": float(abs(rho)), "lowest_hz": f_low, "seconds_in_band": float(on), "chisq": float(chisq),
        "band_share": [round(float(np.real(b * np.conj(rho)) / abs(rho) ** 2 * N_BANDS), 2) for b in parts],
        "leftover loudness": loud(peak), "leftover at": [round(float(t[i_pk]), 3), round(float(f0s[R[:, i_pk].argmax()]), 1)],
        "leftover p": float((1 + np.sum(np.array(ref) >= peak)) / (1 + len(ref))), "n quiet stretches": len(ref),
        "fit loudness / prediction": float(abs(rho) / np.sqrt(hh)), "timing shift ms": float(tau * 1e3), "n_psd": k,
        "gps_arrival": float(t_arr + tau)})
    keep = np.abs(t) < 8
    arr = dict(t=t[keep].astype(np.float32), data=w_data[keep].astype(np.float32), model=w_model[keep].astype(np.float32),
               residual=w_res[keep].astype(np.float32))
    return event, det, stats, arr


def main():
    samples_dir, out = sys.argv[1:3]
    jobs = [(samples_dir, ev, sd, det) for ev, sd in (a.split("=") for a in sys.argv[3:])
            for det in ("H1", "L1", "V1") if os.path.exists(os.path.join(sd, det + ".hdf5"))]
    os.makedirs(out, exist_ok=True)
    res = {}
    with ProcessPoolExecutor(3) as ex:
        for ev, det, st, arr in ex.map(analyse, *zip(*jobs)):
            res.setdefault(ev, {})[det] = st
            if arr is None:
                print(ev, det, st, flush=True)
                continue
            np.savez_compressed(os.path.join(out, f"{ev}_{det}_white.npz"), **arr)
            print(f"{ev} {det} SNR {st['snr']:5.1f}  chi2 {st['chisq']:.2f}  chirp {st['chirp loudness']:5.1f}  "
                  f"leftover {st['leftover loudness']:.1f} (p={st['leftover p']:.2f} of {st['n quiet stretches']}) at {st['leftover at']}  "
                  f"blips {[(b['t_s'], b['hz'], b['loudness']) for b in st['blips within 8 s'][:3]]}  "
                  f"fit/pred {st['fit loudness / prediction']:.2f} dt {st['timing shift ms']:.1f} ms", flush=True)
    json.dump(res, open(os.path.join(out, "glitch_check.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
