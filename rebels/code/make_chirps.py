"""Turn the seven rebels into sound. Left ear = LIGO Hanford, right ear = LIGO Livingston, merger at 6.000 s.

Four layers per event, all 8 s, 48 kHz, 24-bit stereo WAV:
  1_untouched   the recording as published (only the inaudible sub-10 Hz drift removed): hum and rumble
  2_chirp       real data, noise floor flattened (whitened) and kept to the band the merger sings in
  3_chirp_up    the same recording shifted up by 400 Hz so laptop and phone speakers can play it
  4_model       NOT a recording: LVK's best-fit waveform, computed, same timing, to know what to listen for
In layers 2 and 3 every file has the same noise level, so one that sounds louder really was louder.
Layers 1 and 4 are each normalised on their own (gains in chirps.csv).

Usage: python make_chirps.py GLITCH_DIR OUT_DIR EVENT=STRAIN_DIR [EVENT=STRAIN_DIR ...]
"""
import csv, json, os, subprocess, sys, wave
import numpy as np
from scipy.signal import butter, hilbert, resample_poly, sosfiltfilt
from glitch_check import load

FS, OUT_FS, PRE, POST, SHIFT = 4096, 48000, 6.0, 2.0, 400.0
NOISE_DBFS = -25.0                        # same noise loudness in every real-data file
# lowest / highest note kept for each event: the band where its signal lives (heavier pairs sing lower)
BAND = {"GW241127_061008": (30, 240), "GW241225_082815": (25, 190), "GW250813_021200": (30, 350),
        "GW240920_073424": (30, 400), "GW250818_020858": (35, 400), "GW230723_101834": (35, 400),
        "GW241110_124123": (35, 400)}


def write_wav(path, stereo):
    x = np.clip(stereo, -0.999, 0.999)
    pcm = (x * (2 ** 23 - 1)).astype("<i4").T.reshape(-1)
    raw = pcm.view(np.uint8).reshape(-1, 4)[:, :3].tobytes()             # 24-bit little endian
    with wave.open(path, "wb") as w:
        w.setnchannels(2); w.setsampwidth(3); w.setframerate(OUT_FS); w.writeframes(raw)


def to_audio(x):
    y = resample_poly(x, OUT_FS // 32, FS // 32)                          # 4096 -> 48000 Hz
    n, k = int((PRE + POST) * OUT_FS), int(0.03 * OUT_FS)
    y = np.pad(y, (0, max(0, n - len(y))))[:n]
    y[:k] *= np.linspace(0, 1, k); y[-k:] *= np.linspace(1, 0, k)
    return y


def shift_up(x, hz):
    return np.real(hilbert(x) * np.exp(2j * np.pi * hz * np.arange(len(x)) / FS))


def main():
    gdir, out = sys.argv[1:3]
    checks = json.load(open(os.path.join(gdir, "glitch_check.json")))
    os.makedirs(out, exist_ok=True)
    rows = []
    for ev, sdir in (a.split("=") for a in sys.argv[3:]):
        lo, hi = BAND[ev]
        sos = butter(4, [lo, hi], "bandpass", fs=FS, output="sos")
        d = {det: dict(np.load(os.path.join(gdir, f"{ev}_{det}_white.npz"))) for det in ("H1", "L1")}
        # one clock for both ears: Hanford's merger sits at 6.000 s, Livingston keeps its true delay
        t_h, t_l = checks[ev]["H1"]["gps_arrival"], checks[ev]["L1"]["gps_arrival"]
        layers = {k: [] for k in ("1_untouched", "2_chirp", "3_chirp_up", "4_model")}
        snr_peak = {}
        for det, t_arr in (("H1", t_h), ("L1", t_l)):
            t = d[det]["t"] + (t_arr - t_h)
            real, model = (sosfiltfilt(sos, d[det][k].astype(float)) for k in ("data", "model"))
            rms = np.std(real[(np.abs(d[det]["t"]) > 4.5) & (np.abs(d[det]["t"]) < 7.8)])
            g = 10 ** (NOISE_DBFS / 20) / rms
            keep = (t >= -PRE) & (t < POST)
            t0, x = load(os.path.join(sdir, det + ".hdf5"), det)
            i = int(round((t_h - PRE - t0) * FS))
            hp = sosfiltfilt(butter(4, 10, "highpass", fs=FS, output="sos"), x)[i:i + int((PRE + POST) * FS)]
            layers["1_untouched"].append(hp)
            layers["2_chirp"].append(real[keep] * g)
            layers["3_chirp_up"].append(shift_up(real, SHIFT)[keep] * g)
            layers["4_model"].append(model[keep])
            snr_peak[det] = np.abs(real[np.abs(d[det]["t"]) < 0.1]).max() / rms
        gains = {}
        for name in ("1_untouched", "4_model"):
            pk = max(np.abs(x).max() for x in layers[name])
            gains[name] = 10 ** (-6 / 20) / pk
            layers[name] = [x * gains[name] for x in layers[name]]
        for name, chans in layers.items():
            write_wav(os.path.join(out, f"{ev}_{name}.wav"), np.array([to_audio(c) for c in chans]))
        rows.append(dict(event=ev, lowest_hz=lo, highest_hz=hi, hanford_snr=round(checks[ev]["H1"]["snr"], 1),
                         livingston_snr=round(checks[ev]["L1"]["snr"], 1),
                         livingston_delay_ms=round((t_l - t_h) * 1e3, 1),
                         peak_over_noise_hanford=round(snr_peak["H1"], 1), peak_over_noise_livingston=round(snr_peak["L1"], 1),
                         seconds_above_lowest_note=round(checks[ev]["H1"]["seconds_in_band"], 2),
                         model_gain_vs_chirp_db=round(20 * np.log10(gains["4_model"] / g), 1)))
        print(rows[-1], flush=True)
    with open(os.path.join(out, "chirps.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, rows[0].keys()); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    main()
