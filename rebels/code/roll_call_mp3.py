"""Make the listening versions (MP3) from the WAVs of make_chirps.py.

  roll_call.mp3     all seven real recordings in a row, clearest first, 4 s each, shifted up for small speakers
  <EVENT>.mp3       real recording (shifted up), then the computed model at the same pitch, so you know what to hear

Usage: python roll_call_mp3.py WAV_DIR OUT_DIR
"""
import os, subprocess, sys, tempfile, wave
import numpy as np
from make_chirps import OUT_FS, PRE, SHIFT, write_wav
from scipy.signal import hilbert

ORDER = ["GW241127_061008", "GW241225_082815", "GW250813_021200", "GW240920_073424", "GW250818_020858",
         "GW241110_124123", "GW230723_101834"]


def read(path):
    with wave.open(path) as w:
        b = np.frombuffer(w.readframes(w.getnframes()), np.uint8).reshape(-1, 3)
    x = b[:, 0].astype(int) | (b[:, 1].astype(int) << 8) | (b[:, 2].astype(np.int8).astype(int) << 16)
    return x.reshape(-1, 2).T / 2 ** 23


def cut(x, a, b, fade=0.12):
    y = x[:, int((PRE + a) * OUT_FS):int((PRE + b) * OUT_FS)].copy()
    k = int(fade * OUT_FS)
    y[:, :k] *= np.linspace(0, 1, k); y[:, -k:] *= np.linspace(1, 0, k)
    return y


def mp3(x, path):
    with tempfile.NamedTemporaryFile(suffix=".wav") as t:
        write_wav(t.name, x)
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", t.name, "-c:a", "libmp3lame", "-b:a", "160k",
                        "-joint_stereo", "0", path], check=True)


def main():
    src, out = sys.argv[1:3]
    os.makedirs(out, exist_ok=True)
    gap, roll = np.zeros((2, int(0.4 * OUT_FS))), []
    for ev in ORDER:
        real = read(os.path.join(src, f"{ev}_3_chirp_up.wav"))
        model = read(os.path.join(src, f"{ev}_4_model.wav"))
        up = np.real(hilbert(model, axis=1) * np.exp(2j * np.pi * SHIFT * np.arange(model.shape[1]) / OUT_FS)) * 0.6
        roll += [cut(real, -3, 1), gap]
        mp3(np.hstack([cut(real, -3, 1), gap, cut(up, -3, 1)]), os.path.join(out, f"{ev}.mp3"))
    mp3(np.hstack(roll), os.path.join(out, "roll_call.mp3"))


if __name__ == "__main__":
    main()
