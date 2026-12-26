"""Do our likelihoods agree with LVK's own? Two tests for one event.

1. For random posterior samples LVK published, compute the likelihood from the public recordings with LVK's
   waveform, noise curves and calibration, integrated over distance, and compare with the value LVK stored.
2. For random sources, compare the fast engine in joint.py with a brute-force sum over every frequency.

usage: python check_likelihood.py PE.h5 STRAIN_DIR [-n 40]
"""

import argparse
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")  # one thread per worker process, set before numpy loads
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")


import lal
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import logsumexp

import joint
from joint import DETECTORS, DURATION, STEP, AlignedWaveform, FastRecording, Recording


def response(det, ra, dec, psi, gps):
    t = lal.LIGOTimeGPS(gps)
    plus, cross = lal.ComputeDetAMResponse(DETECTORS[det].response, ra, dec, psi, lal.GreenwichMeanSiderealTime(t))
    return plus, cross, lal.TimeDelayFromEarthCenter(DETECTORS[det].location, ra, dec, t)


def calibration(f, p, det):
    """The detector calibration errors LVK fitted for this sample (cubic spline in log frequency)."""
    node, size, turn = (np.array([p[f"recalib_{det}_{k}_{i}"] for i in range(10)]) for k in ("frequency", "amplitude", "phase"))
    a, b = (CubicSpline(np.log10(node), v, bc_type="natural")(np.log10(f)) for v in (size, turn))
    return (1 + a) * (2 + 1j * b) / (2 - 1j * b)


def over_distance(match, power):
    """ln of exp(match x - power x^2 / 2) integrated over LVK's distance prior, x = 1000 Mpc / D."""
    d, prior = joint.distance_prior(6000)
    x = 1000 / d
    return logsumexp(np.outer(np.atleast_1d(match), x) - power * x * x / 2, b=np.gradient(d) * prior)


def against_lvk(rec, n, rng):
    diff, ratio = [], []
    names = "mass_1 mass_2 a_1 a_2 tilt_1 tilt_2 phi_12 phi_jl theta_jn phase".split()
    for i in rng.choice(len(rec.samples), n, replace=False):
        p = rec.samples[i]
        hp, hc = joint.precessing_waveform({k: float(p[k]) for k in names})
        match = power = 0.0
        for d in rec.dets:
            plus, cross, late = response(d, p["ra"], p["dec"], p["psi"], p["geocent_time"])
            h = (plus * hp + cross * hc) * np.exp(-2j * np.pi * rec.f * (p["geocent_time"] + late - rec.t0[d]))
            h = h * calibration(rec.f, p, d)
            dh = 4 / DURATION * np.sum((np.conj(rec.data[d]) * h).real / rec.psd[d])
            hh = 4 / DURATION * np.sum(np.abs(h) ** 2 / rec.psd[d])
            ratio.append(dh / np.sqrt(hh) / np.real(p[f"{d}_matched_filter_snr"]))
            match, power = match + dh, power + hh
        diff.append(over_distance(match, power) - p["log_likelihood"])
    print(f"against LVK, {n} samples: signal-to-noise ratio ours / theirs {np.mean(ratio):.4f} +- {np.std(ratio):.4f}")
    print(
        f"   ln likelihood, ours minus theirs: mean {np.mean(diff):.3f}, scatter {np.std(diff):.3f}, largest {np.abs(diff).max():.3f}"
    )


def against_brute_force(rec, n, rng):
    fast, full, worst = FastRecording(rec), AlignedWaveform(rec.f.copy()), 0.0
    for _ in range(n):
        p = rec.samples[rng.integers(len(rec.samples))]
        shape = 9.42 + rng.normal(0, 0.05), rng.uniform(0.4, 1), *rng.normal(0.05, 0.1, 2)
        cos_inc, ra, dec = rng.uniform(-1, 1), float(p["ra"]), float(p["dec"])
        grid = fast.grid((*shape, cos_inc, ra, dec))
        k, m = np.unravel_index(grid.argmax(), grid.shape)
        h = full(*shape) * np.exp(2j * np.pi * m / joint.N_PHASE)
        times = np.arange(-50, 51) * STEP
        match, power = np.zeros(len(times)), 0.0
        first = response("H1", ra, dec, 0.0, rec.tc)[2]
        for d in rec.dets:
            plus, cross, late = response(d, ra, dec, k * np.pi / 2 / joint.N_PSI, rec.tc)
            s = plus * h * (1 + cos_inc**2) / 2 - 1j * cross * cos_inc * h
            power += 4 / DURATION * np.sum(np.abs(s) ** 2 / rec.psd[d])
            g = 4 / DURATION * np.conj(rec.data[d]) * s / rec.psd[d]
            g *= np.exp(-2j * np.pi * rec.f * (rec.tc + late - first - rec.t0[d]))
            match += [np.sum((g * np.exp(-2j * np.pi * rec.f * t)).real) for t in times]
        slow = logsumexp([over_distance(b, power) for b in match])
        worst = max(worst, abs(slow + np.log(STEP / 0.2) - grid.max()))
    print(f"fast engine against brute force, {n} sources: largest difference in ln likelihood {worst:.3f}")


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("pe"), a.add_argument("strain"), a.add_argument("-n", type=int, default=40)
    a = a.parse_args()
    recording = Recording(a.pe, a.strain)
    against_lvk(recording, a.n, np.random.default_rng(0))
    against_brute_force(recording, 6, np.random.default_rng(3))
