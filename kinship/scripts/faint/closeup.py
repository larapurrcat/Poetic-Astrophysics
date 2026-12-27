"""Look closely at one pair: is the signal what a copy of the target would be, in every detector?

  python closeup.py SAMPLES_DIR STRAIN_DIR LISTS.csv TARGET SIGNAL [-n 4096]

Prints the match with more samples and with a wider search for the loudest template, the turn, and for every detector the
signal-to-noise ratio that the best copy predicts against the one that the recording shows. `miss` is the squared distance
between the two in units of the noise. For a real copy it is about 2 per detector.
"""

import argparse
import os

os.environ.setdefault("OMP_NUM_THREADS", "4")

import numpy as np
import pandas as pd

import match as M

STARTS = [(chirp, q, spin) for chirp in (20, 30, 40, 55, 70, 90, 120) for q, spin in ((0.8, 0.0), (0.4, 0.6), (0.8, -0.6))]


def per_detector(target, rec, k, turned, after):
    """Predicted and measured signal-to-noise (complex) of sample k in every detector, at the best common arrival time."""
    pattern, tau = target.antenna(M.gmst_of(rec.at))
    times = np.arange(-M.REACH, M.REACH, 1 / M.FINE / 2)
    shift = np.exp(2j * np.pi * target.f[:, None] * times)
    size, z = [], []
    for i, (d, w) in rec.segment(target.duration).items():
        h = (pattern[k, i] @ target.coef[k]) @ target.basis * np.exp(-2j * np.pi * target.f * tau[k, i])
        h = h * ((1j if after else -1j) if turned else 1)
        size.append(np.sqrt(np.sum(w * np.abs(h) ** 2)))
        z.append((h.conj() * d) @ shift / size[-1])
    size, z = np.array(size), np.array(z)
    j = int(np.argmax(size @ z.real))
    loudness = size @ z[:, j].real / np.sum(size**2)
    return times[j], loudness, loudness * size, z[:, j]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in "samples strain lists target signal".split():
        p.add_argument(name)
    p.add_argument("-n", type=int, default=4096)
    a = p.parse_args()
    s = pd.read_csv(a.lists, low_memory=False).set_index("name").loc[a.signal]
    path = os.path.join(a.samples, a.target + ".npz")
    when = float(np.median(np.load(path)["geocent_time"]))
    after = s.gps > when
    t = M.Target.cached(path, a.n, os.path.join(a.strain, "targets"))
    rec = M.Recording(os.path.join(a.strain, a.signal + ".npz"), s.gps)
    m = M.match(t, rec, after, keep=True)
    print(f"{a.target} and {a.signal}: {(s.gps - when) / 86400:+.4f} days")
    print(f"LVK: {s.far_per_day:.3g} false alarms per day, p_astro {s.p_astro:.3g}, signal-to-noise {s.snr:.2f}, chirp mass {s.mchirp:.1f}, found by {s.pipelines}")
    print(f"copy: ln evidence {m['lnz']:.2f}, best signal-to-noise {m['snr']:.2f}, effective samples {m['n_eff']:.0f} of {2 * a.n}, turned by a quarter {m['turned']:.0%}, loudness {m['loudness']:.2f}")
    best, chirp, *_ = max(M.loudest(rec, x) for x in STARTS)
    print(f"loudest template of any kind, from {len(STARTS)} starting points: {best:.2f} (chirp mass {chirp:.0f}), so the match is {m['lnz'] - max(best, m['snr']) ** 2 / 2:.1f}")
    for turned, k in zip(*np.unravel_index(np.argsort(m["weights"], axis=None)[::-1][:3], m["weights"].shape)):
        late, loudness, predicted, z = per_detector(t, rec, k, turned, after)
        parts = [f"{M.DETECTORS[i]} predicted {x:.1f}, heard {abs(y):.1f} at {np.degrees(np.angle(y)):+.0f} degrees" for i, x, y in zip(rec.segment(t.duration), predicted, z)]
        print(f"  sample {t.rows[k]}, turn {90 * turned}: " + "; ".join(parts) + f"; miss {np.sum(np.abs(z - predicted) ** 2):.1f}")
