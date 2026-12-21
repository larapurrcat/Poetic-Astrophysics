"""Make a neutral 'portrait' of each event: real sound, real image, real numbers.

Usage: python 03_portrait.py params.csv cache_dir out_dir

For each event with strain in cache_dir/<event>/:
  * whitens each detector (4 s FFT, 2 s overlap) and band-passes 20-500 Hz
  * finds the merger time as the loudest Q-transform pixel within +-1.5 s of the
    catalogue time (names are rounded to the second)
  * picks the detector with the loudest peak as the 'voice'
  * <event>_real.wav    : 6 s of whitened strain around the merger, real speed,
                          resampled to 22.05 kHz, peak-normalised (what the
                          detector actually heard, no synthesis)
  * <event>_qscan.png   : Q-transform of the voice detector, 20-512 Hz, log axis
  * <event>.json        : catalogue parameters + which detectors had data,
                          refined merger GPS, peak normalised energy per detector
"""
import sys, os, csv, json, math
import numpy as np
from scipy.io import wavfile
from scipy.signal import resample_poly
from gwpy.timeseries import TimeSeries
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

params, cache, outdir = sys.argv[1:4]
os.makedirs(outdir, exist_ok=True)
events = list(csv.DictReader(open(params)))

def qpeak(ts, gps):
    q = ts.q_transform(outseg=(gps - 1.5, gps + 1.5), qrange=(4, 64), frange=(20, 512),
                       whiten=True, fduration=2)
    v = q.value; i, j = np.unravel_index(np.argmax(v), v.shape)
    return q, float(q.times.value[i]), float(v.max())

def num(x):
    try:
        f = float(x); return None if math.isnan(f) else f
    except ValueError:
        return x

summary = []
for ev in events:
    name, gps0 = ev["event"], float(ev["gps_approx"])
    d = os.path.join(cache, name)
    dets = {det: TimeSeries.read(os.path.join(d, f"{det}.hdf5"))
            for det in ("H1", "L1", "V1") if os.path.exists(os.path.join(d, f"{det}.hdf5"))}
    if not dets:
        continue
    peaks = {}
    for det, ts in dets.items():
        try:
            q, tp, e = qpeak(ts, gps0); peaks[det] = (q, tp, e)
        except Exception as ex:
            print(name, det, "qscan failed", ex)
    if not peaks:
        continue
    voice = max(peaks, key=lambda k: peaks[k][2])
    q, tmerge, emax = peaks[voice]

    # sound: whitened, band-passed real strain
    w = dets[voice].whiten(4, 2).bandpass(20, 500).crop(tmerge - 4.5, tmerge + 1.5)
    x = w.value / np.max(np.abs(w.crop(tmerge - 0.5, tmerge + 0.2).value)) * 0.9
    x = np.clip(x, -1, 1)
    y = resample_poly(x, 11025, 2048)  # 4096 Hz -> 22050 Hz
    wavfile.write(os.path.join(outdir, f"{name}_real.wav"), 22050, (np.clip(y, -1, 1) * 32767).astype(np.int16))

    # image: neutral Q-scan
    qz = dets[voice].q_transform(outseg=(tmerge - 1.0, tmerge + 0.3), qrange=(4, 64),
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
               merger_gps_refined=round(tmerge, 4),
               qscan_peak_energy={k: round(v[2], 1) for k, v in peaks.items()})
    json.dump(rec, open(os.path.join(outdir, f"{name}.json"), "w"), indent=1)
    summary.append(rec); print(name, voice, round(emax, 1), flush=True)

json.dump(summary, open(os.path.join(outdir, "atlas_index.json"), "w"), indent=1)
