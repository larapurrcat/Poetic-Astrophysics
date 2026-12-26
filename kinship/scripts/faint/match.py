"""Could this recording hold a second, fainter copy of that merger?

A lensed copy is the same wave: same masses, spins, sky position and orientation, only fainter or louder, at another
time, and turned by 0 or by a quarter of a cycle. So LVK's posterior samples of a merger (the "target") predict the
copy completely, apart from its loudness and its arrival time. This module compares that prediction with the public
recording around another signal.

  Target(path)       posterior samples of one merger and their waveforms (IMRPhenomXPHM with precession, set up like in
                     LVK's own analysis of this merger: data/faint/settings.csv)
  Recording(path)    about 100 s of strain around one signal, filtered, with a noise curve per detector
  match(t, r, ...)   ln evidence for a copy of the target in the recording, against pure noise
  loudest(r, ...)    signal-to-noise ratio of the best template of any kind, found by a local search
"""

import csv
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import lal
import lalsimulation as ls
import numba as nb
import numpy as np
import scipy.fft as fft
from scipy.optimize import minimize
from scipy.signal.windows import tukey

RATE, FINE = 2048, 4096  # samples per second: strain files, filter output
F_MIN, F_MAX, F_START = 20.0, 900.0, 13.33
SETTINGS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../data/faint/settings.csv")
DETECTORS = ("H1", "L1", "V1")
RESPONSE = np.array([np.array(lal.cached_detector_by_prefix[d].response, float) for d in DETECTORS])
LOCATION = np.array([lal.cached_detector_by_prefix[d].location for d in DETECTORS])
REACH = 0.06  # the copy may arrive this close to the listed time (seconds, at the Earth's centre)
PSD_SECONDS = 4  # length of the pieces averaged for the noise curve
MARGIN = 0.03  # light crosses the Earth's radius in 0.021 s
LN_A = np.linspace(np.log(0.04), np.log(4.0), 47)  # loudness of the copy relative to the target
UNIT = 1e-21  # strain unit, so that 32-bit numbers do not overflow


def band(duration):
    return np.arange(int(F_MIN * duration), int(F_MAX * duration)) / duration


def typical_noise(f):
    """A smooth O4-like noise curve, only used to condition the compression of waveforms."""
    return 1e-5 * ((20 / f) ** 12 * 40 + (60 / f) ** 2 + 1.2 + (f / 250) ** 2)  # in UNIT^2 per Hz


# ---------------------------------------------------------------- the target


def reference(name):
    """Reference frequency of LVK's analysis: the samples give spin angles and phase at this frequency."""
    with open(SETTINGS) as f:
        for row in csv.DictReader(f):
            if row["target"] == name:
                return float(row["f_ref"])
    raise KeyError(f"{name} is not in {SETTINGS}: add it with settings.py")


def precessing(p, duration, f_ref, spin_taylor):
    """h+ and hx on the analysis band at the sample's own distance."""
    opts = lal.CreateDict()
    if spin_taylor:  # O4 analyses
        ls.SimInspiralWaveformParamsInsertPhenomXHMReleaseVersion(opts, 122022)
        ls.SimInspiralWaveformParamsInsertPhenomXPFinalSpinMod(opts, 2)
        ls.SimInspiralWaveformParamsInsertPhenomXPrecVersion(opts, 320)
    m1, m2 = p["mass_1"] * lal.MSUN_SI, p["mass_2"] * lal.MSUN_SI
    iota, *spins = ls.SimInspiralTransformPrecessingNewInitialConditions(
        p["theta_jn"], p["phi_jl"], p["tilt_1"], p["tilt_2"], p["phi_12"], p["a_1"], p["a_2"], m1, m2, f_ref, p["phase"]
    )
    hp, hc = ls.SimInspiralChooseFDWaveform(
        m1, m2, *spins, p["luminosity_distance"] * 1e6 * lal.PC_SI, iota, p["phase"], 0.0, 0.0, 0.0,
        1 / duration, min(F_START, f_ref) if spin_taylor else F_MIN, 1024.0, f_ref, opts, ls.IMRPhenomXPHM,
    )  # fmt: skip
    a, b = int(F_MIN * duration), int(F_MAX * duration)
    return hp.data.data[a:b] / UNIT, hc.data.data[a:b] / UNIT


NAMES = "mass_1 mass_2 a_1 a_2 tilt_1 tilt_2 phi_12 phi_jl theta_jn phase ra dec psi luminosity_distance".split()


class Target:
    """Waveforms of n posterior samples, compressed: every waveform is a sum of a few basis shapes."""

    def __init__(self, path, n=256, seed=0, loss=1e-4, duration=None):
        z = np.load(path)
        self.name = os.path.basename(path)[:-4]
        rng = np.random.default_rng([seed, *self.name.encode()])
        self.rows = rng.choice(len(z["mass_1"]), n, replace=len(z["mass_1"]) < n)
        self.samples = {k: z[k][self.rows].astype(float) for k in NAMES}
        self.lnl = z["log_likelihood"][self.rows] if "log_likelihood" in z.files else np.full(n, np.nan)
        m1, m2 = z["mass_1"], z["mass_2"]
        self.chirp = float(np.median((m1 * m2) ** 0.6 / (m1 + m2) ** 0.2))
        self.duration = duration or (8 if self.chirp > 14 else 16)  # seconds
        self.setup = reference(self.name), self.name[2:4] >= "23"
        self.f = band(self.duration)
        white = 1 / np.sqrt(typical_noise(self.f))
        h = np.empty((n, 2, len(self.f)), np.complex64)
        for i in range(n):
            pair = precessing({k: float(v[i]) for k, v in self.samples.items()}, self.duration, *self.setup)
            h[i] = np.array(pair) * white
        size = np.sqrt((np.abs(h) ** 2).sum((1, 2), keepdims=True) / 2)
        h /= size
        flat = h.reshape(2 * n, -1)
        lam, v = np.linalg.eigh((flat.conj() @ flat.T).astype(np.complex128))  # <h_i|h_j>
        order = np.argsort(lam)[::-1]
        share = 1 - np.cumsum(lam[order]) / lam.sum()
        j = int(np.searchsorted(-share, -loss)) + 1
        v = v[:, order[:j]]
        lam = lam[order[:j]]
        # flat = coefficients @ basis, with orthonormal basis rows
        self.basis = ((v.T @ flat) / np.sqrt(lam)[:, None]).astype(np.complex64)
        self.coef = (flat @ self.basis.conj().T).reshape(n, 2, j) * size
        self.basis /= white
        self.coef = self.coef.astype(np.complex64)
        self.order = j

    @classmethod
    def cached(cls, path, n, folder):
        """The same target, kept on disk after the first time."""
        import pickle

        name = os.path.basename(path)[:-4]
        file = os.path.join(folder, f"{name}_{n}_{reference(name):g}Hz.pickle")
        if not os.path.exists(file):
            os.makedirs(folder, exist_ok=True)
            with open(file + f".{os.getpid()}", "wb") as f:
                pickle.dump(cls(path, n=n).__dict__, f)
            os.replace(file + f".{os.getpid()}", file)
        t = cls.__new__(cls)
        with open(file, "rb") as f:
            t.__dict__.update(pickle.load(f))
        return t

    def part(self, i, n):
        """Every n-th sample, starting with the i-th."""
        t = self.__class__.__new__(self.__class__)
        t.__dict__.update(self.__dict__)
        t.rows, t.lnl, t.coef = self.rows[i::n], self.lnl[i::n], self.coef[i::n]
        t.samples = {k: v[i::n] for k, v in self.samples.items()}
        return t

    def antenna(self, gmst):
        """F+, Fx and the delay from the Earth's centre, per sample and detector."""
        s = self.samples
        return _antennas(s["ra"], s["dec"], s["psi"], gmst, RESPONSE, LOCATION)


@nb.njit(fastmath=True)
def _antennas(ra, dec, psi, gmst, response, location):
    n, nd = len(ra), len(response)
    f, tau = np.empty((n, nd, 2)), np.empty((n, nd))
    for i in range(n):
        g = gmst - ra[i]
        sg, cg, sd, cd, sp, cp = np.sin(g), np.cos(g), np.sin(dec[i]), np.cos(dec[i]), np.sin(psi[i]), np.cos(psi[i])
        x = (-cp * sg - sp * cg * sd, -cp * cg + sp * sg * sd, sp * cd)
        y = (sp * sg - cp * cg * sd, sp * cg + cp * sg * sd, cp * cd)
        for d in range(nd):
            plus = cross = 0.0
            for k in range(3):
                dx = response[d, k, 0] * x[0] + response[d, k, 1] * x[1] + response[d, k, 2] * x[2]
                dy = response[d, k, 0] * y[0] + response[d, k, 1] * y[1] + response[d, k, 2] * y[2]
                plus += x[k] * dx - y[k] * dy
                cross += x[k] * dy + y[k] * dx
            f[i, d, 0], f[i, d, 1] = plus, cross
            tau[i, d] = -(cd * cg * location[d, 0] - cd * sg * location[d, 1] + sd * location[d, 2]) / 299792458.0
    return f, tau


# ---------------------------------------------------------------- the recording


def gmst_of(gps):
    return lal.GreenwichMeanSiderealTime(lal.LIGOTimeGPS(float(gps))) % (2 * np.pi)


class Recording:
    """Strain around one listed signal. `at` is the time (GPS) where a copy is looked for."""

    def __init__(self, path, at):
        z = dict(np.load(path))
        virgo = os.path.join(os.path.dirname(path), "V1", os.path.basename(path))
        self.start, self.at = float(z["start"]), float(at)
        if os.path.exists(virgo):  # kept in a folder of its own, may start at another second
            v = np.load(virgo)
            if "V1" in v.files:
                late = int(round((float(v["start"]) - self.start) * RATE))
                z["V1"] = np.concatenate([np.full(max(late, 0), np.nan, np.float32), v["V1"][max(-late, 0) :]])
        self.x, self.noise = {}, {}
        for i, d in enumerate(DETECTORS):
            if d not in z or len(z[d]) < 60 * RATE:
                continue
            x = z[d].astype(float) / UNIT
            good = np.isfinite(x)
            if good.mean() < 0.3:
                continue
            x = highpass(np.where(good, x, 0.0), good)
            n = PSD_SECONDS * RATE
            seg = [x[k : k + n] for k in range(0, len(x) - n + 1, n // 2) if good[k : k + n].all()]
            if len(seg) < 12:
                continue
            w = np.hanning(n)
            p = 2 * np.abs(np.fft.rfft(np.array(seg) * w, axis=1)) ** 2 / (RATE * (w**2).sum())
            bias = np.log(2) * (1 + 0.72 / len(seg))  # median against mean of an exponential distribution
            self.x[i], self.noise[i] = (x, good), np.median(p, axis=0) / bias
        self.dets = sorted(self.x)
        self.cache = {}

    def segment(self, duration, at=None):
        """Weighted data 4 df d(f) / S(f) and weight 4 df / S(f) on the band; time zero is `at`."""
        at = self.at if at is None else at
        key = (duration, at)
        if key not in self.cache:
            f, n = band(duration), int(duration * RATE)
            out = {}
            for i in self.dets:
                x, good = self.x[i]
                k0 = int(round((at + 2 - duration - self.start) * RATE))
                if k0 < 0 or k0 + n > len(x) or not good[k0 + n - 4 * RATE : k0 + n - RATE].all():
                    continue
                w = 4 / duration / np.interp(f, np.arange(len(self.noise[i])) / PSD_SECONDS, self.noise[i])
                d = fft.rfft(x[k0 : k0 + n] * tukey(n, 1.6 / duration))[int(F_MIN * duration) : int(F_MAX * duration)] / RATE
                d *= np.exp(2j * np.pi * f * (at - self.start - k0 / RATE))
                out[i] = ((d * w).astype(np.complex64), w.astype(np.float32))
            self.cache = {key: out}
        return self.cache[key]


class Prepared:
    """The two segments (8 and 16 s) of a recording, computed once and read back quickly."""

    def __init__(self, path, at):
        self.at, self.cache = float(at), {}
        with np.load(path) as z:
            self.dets = [int(i) for i in z["dets"]]
            self.data = {k: z[k] for k in z.files if k != "dets"}

    @staticmethod
    def save(rec, path):
        out = {f"{kind}{duration}_{i}": v for duration in (8, 16) for i, pair in rec.segment(duration).items() for kind, v in zip("dw", pair)}
        np.savez(path, dets=np.array(rec.dets, int), **out)

    def segment(self, duration, at=None):
        if duration not in self.cache:
            keys = [i for i in self.dets if f"d{duration}_{i}" in self.data]
            self.cache[duration] = {i: (self.data[f"d{duration}_{i}"], self.data[f"w{duration}_{i}"]) for i in keys}
        return self.cache[duration]


def highpass(x, good, corner=15.0):
    n = len(x)
    f = np.fft.rfftfreq(n, 1 / RATE)
    y = np.fft.irfft(np.fft.rfft(x * tukey(n, 0.02)) / (1 + (corner / np.maximum(f, 1e-3)) ** 16), n)
    y[~good] = 0
    return y


def _filter(weighted, shapes, duration, half):
    """<shape|data> against time shift, for times -half .. half around zero in steps of 1/FINE."""
    n = int(duration * FINE)
    pad = np.zeros((len(shapes), n), np.complex64)
    a = int(F_MIN * duration)
    pad[:, a : a + shapes.shape[1]] = weighted * shapes.conj()
    z = fft.ifft(pad, axis=1, overwrite_x=True) * n
    return np.concatenate([z[:, -half:], z[:, : half + 1]], axis=1)


@nb.njit(fastmath=True)
def _coherent(z, pattern, tau, extra, total):
    """Sum over detectors of F+ z+ + Fx zx, each at its own arrival time (cubic interpolation)."""
    n = total.shape[1]
    c = np.empty(4, np.float32)
    for k in range(total.shape[0]):
        row = total[k]
        row[:] = 0
        for d in range(len(z)):
            s = tau[k, d] * FINE
            i0 = int(np.floor(s))
            w = s - i0
            c[0], c[1] = -w * (w - 1) * (w - 2) / 6, (w + 1) * (w - 1) * (w - 2) / 2
            c[2], c[3] = -(w + 1) * w * (w - 2) / 2, (w + 1) * w * (w - 1) / 6
            o = extra + i0 - 1
            for p in range(2):
                f = np.float32(pattern[k, d, p])
                c0, c1, c2, c3 = f * c[0], f * c[1], f * c[2], f * c[3]
                y = z[d, k, p, o : o + n + 3]
                for t in range(n):
                    row[t] += c0 * y[t] + c1 * y[t + 1] + c2 * y[t + 2] + c3 * y[t + 3]


@nb.njit(fastmath=True)
def _evidence(total, power, sign):
    """ln of the likelihood ratio (copy against noise) for each turn and sample, summed over arrival time (ms) and loudness.

    For one time and turn the integral over ln(loudness) is exp(r^2 / 2) sqrt(2 pi) / r (1 + 1 / r^2), with r the
    signal-to-noise ratio. Loudness is limited to the range of LN_A, with a flat prior in ln(loudness).
    """
    nk, n = total.shape
    root = np.sqrt(power)
    peak = np.zeros((2, nk))
    for k in range(nk):
        for t in range(n):
            peak[0, k] = max(peak[0, k], total[k, t].real / root[k])
            peak[1, k] = max(peak[1, k], sign * total[k, t].imag / root[k])
    top = max(peak.max() ** 2 / 2, 2.0)
    low = np.sqrt(2 * max(top - 14, 2.0))
    out = np.full((2, nk), -1e300)
    for turn in range(2):
        for k in range(nk):
            s = 0.0
            if peak[turn, k] > low:
                for t in range(n):
                    r = (sign * total[k, t].imag if turn else total[k, t].real) / root[k]
                    if r > low and LN_A[0] < np.log(r / root[k]) < LN_A[-1]:
                        s += np.exp(r * r / 2 - top) / r * (1 + 1 / (r * r))
            if s > 0:
                out[turn, k] = np.log(s * 1000 / FINE * np.sqrt(2 * np.pi) / (LN_A[-1] - LN_A[0])) + top
    return out, peak


def match(target, rec, after=True, at=None, keep=False):
    """ln evidence for a copy of the target in the recording, against noise.

    The average runs over the target's samples, both turns (0 and a quarter cycle; the later copy is the turned one),
    the arrival time (counted in milliseconds) and the loudness.
    """
    data = rec.segment(target.duration, at)
    if not data:
        return dict(lnz=-np.inf, snr=0.0, n_det=0)
    half = int(REACH * FINE)
    extra = int(MARGIN * FINE)
    n = len(target.rows)
    z, norm = [], []
    for i, (d, w) in data.items():
        series = _filter(d, target.basis, target.duration, half + extra)
        c = target.coef.conj()
        z.append((c.reshape(2 * n, -1) @ series).reshape(n, 2, -1))
        cg = c @ ((target.basis.conj() * w) @ target.basis.T)
        norm.append(
            np.column_stack(
                [np.einsum("kj,kj->k", cg[:, p], target.coef[:, q]).real for p, q in ((0, 0), (1, 1), (0, 1))]
            )
        )
    pick = list(data)
    pattern, tau = target.antenna(gmst_of(rec.at if at is None else at))
    pattern, tau, norm = pattern[:, pick].copy(), tau[:, pick].copy(), np.array(norm)
    power = np.sum(
        pattern[..., 0].T ** 2 * norm[..., 0]
        + pattern[..., 1].T ** 2 * norm[..., 1]
        + 2 * pattern[..., 0].T * pattern[..., 1].T * norm[..., 2],
        axis=0,
    )
    total = np.empty((n, 2 * half + 1), np.complex64)
    _coherent(np.array(z), pattern, tau, extra, total)
    lnl, peak = _evidence(total, power, 1.0 if after else -1.0)
    m = lnl.max()
    w = np.exp(lnl - m)
    loudness = peak / np.sqrt(power)
    out = dict(
        lnz=float(m + np.log(0.5 * w.sum() / n)), snr=float(peak.max()), n_det=len(data),
        n_eff=float(w.sum() ** 2 / (w**2).sum()), loudness=float(np.sum(w * loudness) / w.sum()),
        turned=float(w[1].sum() / w.sum()), expected=float(np.sqrt(np.sum(w * power) / w.sum())),
    )  # fmt: skip
    if keep:
        out.update(weights=w / w.sum(), ln_loudness=np.log(np.maximum(loudness, 1e-9)), heard=np.sqrt(power))
    return out


# ---------------------------------------------------------------- the best template of any kind


class Aligned:
    """IMRPhenomXAS (no precession), face-on at 1000 Mpc, on the analysis band."""

    def __init__(self, duration):
        self.f = lal.CreateREAL8Vector(len(band(duration)))
        self.f.data = band(duration)

    def __call__(self, chirp, q, s1, s2):
        m1 = chirp * (1 + q) ** 0.2 * q**-0.6 * lal.MSUN_SI
        hp, _ = ls.SimInspiralChooseFDWaveformSequence(
            0.0, m1, m1 * q, 0.0, 0.0, s1, 0.0, 0.0, s2, F_MIN, 1e9 * lal.PC_SI, 0.0, lal.CreateDict(), ls.IMRPhenomXAS, self.f
        )
        return hp.data.data / UNIT


SHAPES = {}


def template_snr(rec, duration, x, at=None):
    """Network signal-to-noise of one template, as a normal search would report it.

    Best phase and time in every detector, with Hanford and Livingston at most 15 ms apart and Virgo at most 30 ms.
    Virgo counts only above 4, like in LVK's searches.
    """
    if duration not in SHAPES:
        SHAPES[duration] = Aligned(duration)
    chirp, q, s = np.exp(x[0]), x[1], x[2]
    if not 4 < chirp < 250:
        return 0.0
    try:
        h = SHAPES[duration](chirp, q, s, s).astype(np.complex64)
    except RuntimeError:  # merges below 20 Hz
        return 0.0
    half, series = int((REACH + 0.03) * FINE), {}
    for i, (d, w) in rec.segment(duration, at).items():
        power = np.sum(w * np.abs(h) ** 2)
        if not power > 0:
            return 0.0
        series[i] = np.abs(_filter(d, h[None], duration, half)[0]) ** 2 / power
    total = 0
    for i, y in series.items():
        if i == 0 or len(series) == 1 or (i == 1 and 0 not in series):
            total = y
        else:
            k = int((0.030 if i == 2 else 0.015) * FINE)
            near = np.lib.stride_tricks.sliding_window_view(np.pad(y, k), 2 * k + 1).max(1)
            total = total + (np.where(near > 16, near, 0) if i == 2 else near)
    return float(np.sqrt(np.max(total)))


def loudest(rec, start, at=None, evaluations=120):
    """Local search over chirp mass, mass ratio and (shared) spin, from a given template."""
    chirp, q, s = start
    duration = 8 if chirp > 14 else 16
    q, s = np.clip(q, 0.07, 0.99), np.clip(s, -0.95, 0.95)

    def miss(v):
        x = (v[0], 1 / (1 + np.exp(-v[1])) * 0.95 + 0.05, 0.98 * np.tanh(v[2]))
        return -template_snr(rec, duration, x, at)

    y = (q - 0.05) / 0.95
    v0 = np.array([np.log(chirp), np.log(y / (1 - y + 1e-9)), np.arctanh(s / 0.98)])
    size = np.array([min(0.002 * (chirp / 8) ** 2.2, 0.15), 0.6, 0.25])
    simplex = np.vstack([v0] + [v0 + size * e for e in np.eye(3)])
    r = minimize(miss, v0, method="Nelder-Mead", options=dict(initial_simplex=simplex, maxfev=evaluations, xatol=1e-4, fatol=5e-3))
    return -r.fun, float(np.exp(r.x[0])), float(1 / (1 + np.exp(-r.x[1])) * 0.95 + 0.05), float(0.98 * np.tanh(r.x[2]))
