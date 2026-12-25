"""Make a neutral 'portrait' of each event: real sound, real image, real numbers.

Usage: python 03_portrait.py params.csv gwosc_events.json cache_dir out_dir

For each event with strain in cache_dir/<event>/:
  * whitens each detector (4 s FFT, 2 s overlap) and band-passes 20-500 Hz
  * uses the GWOSC catalogue merger time and only the detectors used by LVK
  * picks as the 'voice' the detector with the most Q-transform energy within
    +-0.1 s of the merger, below 1.5x the expected ringdown frequency
    (from final mass, final spin and redshift)
  * <event>_real.wav    : 8 s of whitened strain (6.5 s before to 1.5 s after) around the merger, real speed,
                          resampled to 22.05 kHz, peak-normalised (what the
                          detector actually heard, no synthesis)
  * <event>_qscan.png   : Q-transform of the voice detector, 20-512 Hz, log axis
  * <event>.json        : catalogue parameters + which detectors had data,
                          merger GPS, expected ringdown frequency, peak energy per detector
"""
import sys, os, csv, json, math
import numpy as np
from scipy.io import wavfile
from scipy.signal import resample_poly
from gwpy.timeseries import TimeSeries
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

params, evfile, cache, outdir = sys.argv[1:5]
info = json.load(open(evfile))
os.makedirs(outdir, exist_ok=True)
events = list(csv.DictReader(open(params)))

def f_ringdown(mf_src, af, z):
    """Fundamental (l=m=2) ringdown frequency in the detector frame (Berti fit)."""
    m_sec = mf_src * (1 + z) * 4.925491e-6
    return (1.5251 - 1.1568 * (1 - af) ** 0.1292) / (2 * np.pi * m_sec)

def chirp_time(mc_src, z, f_low=30.0):
    """Leading-order (Newtonian) time for the chirp to sweep from f_low to merger."""
    mc = mc_src * (1 + z) * 4.925491e-6
    return 5 / 256 * (np.pi * f_low) ** (-8 / 3) * mc ** (-5 / 3)

def qpeak(ts, gps, fmax):
    q = ts.q_transform(outseg=(gps - 0.1, gps + 0.1), qrange=(4, 64), frange=(20, 512),
                       whiten=True, fduration=2)
    v = q.value[:, q.frequencies.value <= fmax]
    i, j = np.unravel_index(np.argmax(v), v.shape)
    return float(q.times.value[i]), float(v.max())

def finite_span(ts, gps, min_len=16):
    """Crop to the stretch of valid (non-NaN) data that contains the merger.
    Open data has NaN where a detector was not in observing mode."""
    ok = np.isfinite(ts.value)
    if ok.all():
        return ts
    t = ts.times.value; k = int(np.argmin(np.abs(t - gps)))
    if not ok[k]:
        return None
    a = k
    while a > 0 and ok[a - 1]: a -= 1
    b = k
    while b < len(ok) - 1 and ok[b + 1]: b += 1
    if t[b] - t[a] < min_len or gps - t[a] < 8 or t[b] - gps < 3:
        return None
    return ts[a:b + 1]

def num(x):
    try:
        f = float(x); return None if math.isnan(f) else f
    except ValueError:
        return x

summary = []
for ev in events:
    name = ev["event"]; gps0 = info[name]["gps"]
    d = os.path.join(cache, name)
    dets = {det: TimeSeries.read(os.path.join(d, f"{det}.hdf5"))
            for det in info[name]["detectors"] if os.path.exists(os.path.join(d, f"{det}.hdf5"))}
    if len(dets) < len(info[name]["detectors"]):
        print(name, "waiting for data"); continue
    gaps = {}
    for det in list(dets):
        c = finite_span(dets[det], gps0)
        if c is None:
            gaps[det] = "no usable data around merger"; del dets[det]
        elif len(c) < len(dets[det]):
            gaps[det] = f"cropped to {c.duration.value:.0f} s of valid data"; dets[det] = c
    try:
        fr = f_ringdown(float(ev["final_mass_source_median"]), float(ev["final_spin_median"]),
                        float(ev["redshift_median"]))
        fr = fr if np.isfinite(fr) else 512 / 1.5
    except ValueError:
        fr = 512 / 1.5
    if not dets:
        continue
    peaks = {}
    for det, ts in dets.items():
        try:
            tp, e = qpeak(ts, gps0, 1.5 * fr); peaks[det] = (tp, e)
        except Exception as ex:
            print(name, det, "qscan failed", ex)
    if not peaks:
        continue
    voice = max(peaks, key=lambda k: peaks[k][1])
    tpeak, emax = peaks[voice]
    tmerge = gps0

    # sound: whitened, band-passed real strain
    fft = 4 if dets[voice].duration.value >= 32 else 2
    w = dets[voice].whiten(fft, fft / 2).bandpass(20, 500).crop(tmerge - 6.5, tmerge + 1.5)
    x = w.value / np.max(np.abs(w.crop(tmerge - 0.5, tmerge + 0.2).value)) * 0.9
    x = np.clip(x, -1, 1)
    y = resample_poly(x, 11025, 2048)  # 4096 Hz -> 22050 Hz
    wavfile.write(os.path.join(outdir, f"{name}_real.wav"), 22050, (np.clip(y, -1, 1) * 32767).astype(np.int16))

    # image: neutral Q-scan
    # window long enough to show the chirp from ~30 Hz (light binaries chirp for seconds)
    tau = float(np.clip(1.2 * chirp_time(float(ev["chirp_mass_source_median"]),
                                         float(ev["redshift_median"])), 1.0, 6.0))
    qz = dets[voice].q_transform(outseg=(tmerge - tau, tmerge + 0.3), qrange=(4, 64),
                                 frange=(20, 512), whiten=True, fduration=2)
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.pcolormesh(qz.times.value - tmerge, qz.frequencies.value, qz.value.T,
                  shading="auto", cmap="viridis", vmin=0, vmax=max(10, np.percentile(qz.value, 99.9)))
    ax.set_yscale("log"); ax.set_ylim(20, 512)
    ax.set_xlabel("seconds from merger"); ax.set_ylabel("frequency [Hz]")
    ax.set_title(f"{name}  ·  {voice} Q-scan  ·  real data (GWOSC)")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, f"{name}_qscan.png"), dpi=110); plt.close(fig)

    rec = {k: num(v) for k, v in ev.items()}
    rec.update(detectors_with_data=sorted(dets), voice_detector=voice,
               data_gaps=gaps, merger_gps=gps0, ringdown_hz_detector_frame=round(fr, 1),
               qscan_peak_time_offset={k: round(v[0] - gps0, 4) for k, v in peaks.items()},
               qscan_window_s=round(tau + 0.3, 2), qscan_peak_energy={k: round(v[1], 1) for k, v in peaks.items()})
    json.dump(rec, open(os.path.join(outdir, f"{name}.json"), "w"), indent=1)
    summary.append(rec); print(name, voice, round(emax, 1), flush=True)

json.dump(summary, open(os.path.join(outdir, "atlas_index.json"), "w"), indent=1)
