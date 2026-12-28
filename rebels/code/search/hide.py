"""Hide computed mergers in raw recordings, to learn which ones our search misses.

Usage: python hide.py FILES.csv FAKES.csv HOW_MANY BLOCKS SEED
FILES.csv comes from lot.py. We pick BLOCKS files at random among those with both detectors on nearly all the time, and
spread HOW_MANY fakes over them. Loudness (Hanford and Livingston together) 7 to 14, chi_eff -0.8 to +0.5, both even;
chirp mass 8 to 45 suns (even in ln), mass ratio 0.3 to 1, any tilt and sky position. scan.py --hide FAKES.csv adds them.
"""
import csv, os, sys
import numpy as np

RATE, SPAN, MERGER_AT = 4096, 32, 28                                   # samples per second; length of a wave (s); where it merges
NAMES = ["m1", "m2", "s1x_n", "s1y_n", "s1z", "s2x_n", "s2y_n", "s2z", "iota", "phi_ref", "psi", "ra", "dec"]


def draw(n, rng):
    m = 400000
    q, a1, a2 = rng.uniform(0.3, 1, m), rng.uniform(0, 0.99, m), rng.uniform(0, 0.99, m)
    c1, c2 = rng.uniform(-1, 1, (2, m))
    chi = (a1 * c1 + q * a2 * c2) / (1 + q)
    out = []
    for goal in rng.permutation(np.linspace(-0.8, 0.5, n)):
        i = int(rng.choice(np.flatnonzero(abs(chi - goal) < 0.01)))
        mc, (f1, f2) = np.exp(rng.uniform(np.log(8), np.log(45))), rng.uniform(0, 2 * np.pi, 2)
        m1 = mc * (1 + q[i]) ** 0.2 / q[i] ** 0.6
        s1, s2 = a1[i] * np.sqrt(1 - c1[i] ** 2), a2[i] * np.sqrt(1 - c2[i] ** 2)
        out.append(dict(m1=m1, m2=m1 * q[i], s1x_n=s1 * np.cos(f1), s1y_n=s1 * np.sin(f1), s1z=a1[i] * c1[i], s2x_n=s2 * np.cos(f2), s2y_n=s2 * np.sin(f2),
                        s2z=a2[i] * c2[i], iota=np.arccos(rng.uniform(-1, 1)), phi_ref=rng.uniform(0, 2 * np.pi), psi=rng.uniform(0, np.pi),
                        ra=rng.uniform(0, 2 * np.pi), dec=np.arcsin(rng.uniform(-1, 1)), chi_eff=chi[i], mchirp=mc, loudness=rng.uniform(7, 14)))
    return out


def main(files, out, n, blocks, seed):
    rng, n, blocks = np.random.default_rng(int(seed)), int(n), int(blocks)
    full = [r for r in csv.DictReader(open(files)) if int(r["seconds_both_on"]) >= 4000]
    picked = sorted(rng.choice(len(full), blocks, replace=False))
    rows, each = [], n // blocks
    for k, f in enumerate(draw(n, rng)):
        start = int(full[picked[k // each]]["gps_start"])
        when = start + 150 + (k % each + rng.uniform(0.25, 0.75)) * (4096 - 300) / each
        rows.append(dict(block=start, gps=round(when, 4), **{a: float(f"{b:.6g}") for a, b in f.items()}))
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    print(len(rows), "fakes in the files that start at", *(full[i]["gps_start"] for i in picked))


def add(x, start, asd, fakes):
    """Add the fakes to a recording. X: strain per detector, ASD: noise curve per detector in steps of 1/16 Hz."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    from cogwheel import waveform
    from measure import HEAVY, LOW_NOTE, LVK
    f = np.arange(0, RATE / 2 + 1 / SPAN, 1 / SPAN)
    on = (f >= 18) & (f <= 1000)
    for r in fakes:
        make = waveform.WaveformGenerator(tuple(x), r["gps"], 0.0, "IMRPhenomXPHM", lalsimulation_commands=LVK)
        heavy = (r["m1"] * r["m2"]) ** 0.6 / (r["m1"] + r["m2"]) ** 0.2 > HEAVY
        par = {**{k: r[k] for k in NAMES}, "d_luminosity": 1000.0, "f_ref": LOW_NOTE if heavy else 70.0, "l1": 0.0, "l2": 0.0, "t_geocenter": 0.0}
        h = np.zeros((len(x), len(f)), complex)
        h[:, on] = make.get_strain_at_detectors(f[on], par)
        size = np.sqrt(4 / SPAN * sum(np.sum(np.abs(h[i, on]) ** 2 / np.interp(f[on], np.arange(len(asd[d])) / 16, asd[d]) ** 2) for i, d in enumerate(x)))
        first = int(round((r["gps"] - MERGER_AT - start) * RATE))
        late = r["gps"] - MERGER_AT - start - first / RATE
        wave = np.fft.irfft(h * np.exp(-2j * np.pi * f * (MERGER_AT + late)) * r["loudness"] / size, SPAN * RATE, axis=1) * RATE
        for i, d in enumerate(x):
            x[d][first:first + SPAN * RATE] += wave[i]


def read(path, block):
    return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(path)) if int(float(r["block"])) == int(block)]


if __name__ == "__main__":
    main(*sys.argv[1:])
