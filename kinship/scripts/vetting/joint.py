"""One source heard twice, or two sources? A joint analysis of two public recordings.

The likelihood uses the public strain (GWOSC, 4 kHz), LVK's own noise curves and an aligned-spin waveform
(IMRPhenomXAS). Arrival time, distance, polarisation and phase are integrated numerically, which leaves
seven parameters: chirp mass, mass ratio, two spins, inclination and sky position.

If the two recordings are copies of one wave, they share all seven, plus polarisation and phase. Arrival
time and distance (that is, magnification) stay separate, and the lens may turn the second wave by a fixed
angle, the twist. The script returns the evidence for each recording alone and for the pair at 64 twists.

Nested sampling finds where the probability sits; importance sampling then measures the evidences
independently and gives their errors.

usage: python joint.py PE_1.h5 STRAIN_DIR_1 PE_2.h5 STRAIN_DIR_2 OUT_DIR [--planted SEED --twist DEG] [--procs 4]

--planted SEED replaces both recordings with simulated noise of the same quality that contains one source
twice, at the loudness of the real pair (positive control).
"""

import argparse
import json
import multiprocessing as mp
import os
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import astropy.units as u
import h5py
import lal
import lalsimulation as ls
import numba as nb
import numpy as np
from astropy.cosmology import FlatLambdaCDM
from scipy.signal import cheby1, sosfreqz
from scipy.signal.windows import tukey

LABEL = "C00:IMRPhenomXPHM-SpinTaylor:Bilby"  # the LVK analysis whose settings and noise curves we use
F_MIN, F_MAX, F_REF, F_START = 20.0, 1600.0, 20.0, 13.33  # Hz
DURATION, RATE = 32.0, 4096  # seconds, samples per second
STEP = 1e-4  # time grid, seconds
HALF_WIDTH = {"H1": 50, "L1": 155, "V1": 330}  # half width of the time grid per detector, in steps
N_PHASE, N_PSI = 64, 16  # grid for phase (and twist) and for polarisation
FIDUCIAL = (9.42, 0.72, 0.05, 0.05)  # reference waveform for relative binning: chirp mass, mass ratio, spins
CHIRP_RANGE = (9.10, 9.70)  # detector-frame chirp mass range shared by all runs, solar masses
Q_MIN, SPIN_MAX = 0.06, 0.99
DETECTORS = {d: lal.cached_detector_by_prefix[d] for d in ("H1", "L1", "V1")}


# ---------------------------------------------------------------- data


def gwosc_gain(f):
    """Gain of the low-pass filter GWOSC applies (forwards and backwards) when it makes the 4 kHz files."""
    _, h = sosfreqz(cheby1(8, 0.05, 0.2, output="sos"), worN=2 * np.pi * np.asarray(f) / 16384)
    return np.abs(h) ** 2


class Recording:
    """Strain, noise curves and LVK samples of one event, cut and windowed as in LVK's analysis."""

    def __init__(self, pe_file, strain_dir):
        with h5py.File(pe_file) as pe:
            g = pe[LABEL]
            self.samples = g["posterior_samples"][:]
            start = float(np.ravel(g["meta_data/meta_data/start_time"][()])[0])
            curves = {d: g[f"psds/{d}"][:] for d in sorted(g["psds"])}
        self.dets = list(curves)
        self.tc = float(np.median(self.samples["H1_time"]))
        n = int(DURATION * RATE)
        freq = np.arange(n // 2 + 1) / DURATION
        band = (freq >= F_MIN) & (freq <= F_MAX)
        self.f = freq[band]
        self.data, self.psd, self.t0 = {}, {}, {}
        for d in self.dets:
            with h5py.File(os.path.join(strain_dir, f"{d}.hdf5")) as h:
                s = h[list(h)[0]]
                x0, dx = float(s.attrs["x0"]), float(s.attrs["dx"])
                k = int(round((start - x0) / dx))
                x = s[k : k + n].astype(float)
            assert len(x) == n and np.isfinite(x).all()
            self.t0[d] = x0 + k * dx
            self.data[d] = (np.fft.rfft(x * tukey(n, 2 / DURATION)) / RATE)[band] / gwosc_gain(self.f)
            self.psd[d] = np.interp(self.f, curves[d][:, 0], curves[d][:, 1])

    def plant(self, source, snr, turn, seed):
        """Replace the data by Gaussian noise with the same noise curves plus one precessing source."""
        rng = np.random.default_rng(seed)
        hp, hc = precessing_waveform(source)
        gps = lal.LIGOTimeGPS(self.tc)
        gmst = lal.GreenwichMeanSiderealTime(gps)
        ra, dec, psi = source["ra"], source["dec"], source["psi"]
        arrive = {d: lal.TimeDelayFromEarthCenter(DETECTORS[d].location, ra, dec, gps) for d in self.dets}
        signal = {}
        for d in self.dets:
            fp, fx = lal.ComputeDetAMResponse(DETECTORS[d].response, ra, dec, psi, gmst)
            shift = np.exp(-2j * np.pi * self.f * (self.tc + arrive[d] - arrive["H1"] - self.t0[d]))
            signal[d] = (fp * hp + fx * hc) * shift * turn
        power = sum(4 / DURATION * np.sum(np.abs(signal[d]) ** 2 / self.psd[d]) for d in self.dets)
        for d in self.dets:
            sigma = np.sqrt(self.psd[d] * DURATION / 4)
            noise = rng.standard_normal(len(self.f)) + 1j * rng.standard_normal(len(self.f))
            self.data[d] = snr / np.sqrt(power) * signal[d] + sigma * noise


def precessing_waveform(p):
    """h+ and hx on the analysis grid (IMRPhenomXPHM with LVK's settings)."""
    opts = lal.CreateDict()
    ls.SimInspiralWaveformParamsInsertPhenomXHMReleaseVersion(opts, 122022)
    ls.SimInspiralWaveformParamsInsertPhenomXPFinalSpinMod(opts, 2)
    ls.SimInspiralWaveformParamsInsertPhenomXPrecVersion(opts, 320)
    m1, m2 = p["mass_1"] * lal.MSUN_SI, p["mass_2"] * lal.MSUN_SI
    iota, *spins = ls.SimInspiralTransformPrecessingNewInitialConditions(
        p["theta_jn"], p["phi_jl"], p["tilt_1"], p["tilt_2"], p["phi_12"], p["a_1"], p["a_2"], m1, m2, F_REF, p["phase"]
    )
    hp, hc = ls.SimInspiralChooseFDWaveform(
        m1, m2, *spins, 1e9 * lal.PC_SI, iota, p["phase"], 0.0, 0.0, 0.0,
        1 / DURATION, F_START, 1792.0, F_REF, opts, ls.IMRPhenomXPHM,
    )  # fmt: skip
    a, b = int(F_MIN * DURATION), int(F_MAX * DURATION) + 1
    return hp.data.data[a:b].copy(), hc.data.data[a:b].copy()


def random_source(recording, rng):
    names = "mass_1 mass_2 a_1 a_2 tilt_1 tilt_2 phi_12 phi_jl theta_jn phase ra dec psi".split()
    row = recording.samples[rng.integers(len(recording.samples))]
    return {k: float(row[k]) for k in names}


def plant_twin(recordings, seed, twist, snr=(11.5, 13.6)):
    """Put one source into both recordings, the second time turned by the twist (degrees). Returns the source."""
    source = random_source(recordings[2], np.random.default_rng([7, seed]))
    recordings[1].plant(source, snr[0], 1.0, [seed, 1])
    recordings[2].plant(source, snr[1], np.exp(1j * np.radians(twist)), [seed, 2])
    return source


# ---------------------------------------------------------------- fast likelihood


class AlignedWaveform:
    """IMRPhenomXAS on a fixed list of frequencies, face-on, at 1000 Mpc."""

    def __init__(self, f):
        self.f = lal.CreateREAL8Vector(len(f))
        self.f.data = f

    def __call__(self, chirp, q, s1, s2):
        m1 = chirp * (1 + q) ** 0.2 * q**-0.6 * lal.MSUN_SI
        hp, _ = ls.SimInspiralChooseFDWaveformSequence(
            0.0, m1, m1 * q, 0.0, 0.0, s1, 0.0, 0.0, s2, F_REF, 1e9 * lal.PC_SI, 0.0, lal.CreateDict(), ls.IMRPhenomXAS, self.f
        )
        return hp.data.data


def bin_edges(max_phase=0.15):
    """Frequency bins in which the phase of any plausible waveform differs smoothly from the reference."""
    powers = np.array([-5 / 3, -2 / 3, 1, 5 / 3, 7 / 3])
    f = np.linspace(F_MIN, F_MAX, 200001)
    scale = 2 * np.pi / np.abs(np.where(powers < 0, F_MIN, F_MAX) ** powers)
    phase = np.sum([np.sign(k) * c * f**k for k, c in zip(powers, scale)], axis=0)
    phase -= phase[0]
    at = np.interp(np.linspace(0, phase[-1], int(phase[-1] / max_phase) + 1), phase, f)
    return np.unique(np.round((at - F_MIN) * DURATION).astype(int))


class FastRecording:
    """Summary data of one recording for relative binning (arXiv:1806.08792)."""

    def __init__(self, rec):
        edges = bin_edges()
        idx, nbin, n = edges[:-1], len(edges) - 1, edges[-1]
        self.edges = rec.f[edges]
        self.width = np.diff(self.edges)
        self.waveform = AlignedWaveform(self.edges.copy())
        reference = AlignedWaveform(rec.f[: n + 1].copy())(*FIDUCIAL)
        self.reference = reference[edges]
        f, h = rec.f[:n], reference[:n]
        df = f - (0.5 * (self.edges[1:] + self.edges[:-1]))[np.repeat(np.arange(nbin), np.diff(edges))]
        filters, self.power, self.power_slope, self.n_time = [], [], [], []
        for d in rec.dets:
            tau = np.arange(-HALF_WIDTH[d], HALF_WIDTH[d] + 1) * STEP
            base = 4 / DURATION * np.conj(rec.data[d][:n]) * h / rec.psd[d][:n]
            base *= np.exp(-2j * np.pi * f * (rec.tc - rec.t0[d]))
            out = np.empty((2 * nbin, len(tau)), complex)
            for j, t in enumerate(tau):
                g = base * np.exp(-2j * np.pi * f * t)
                out[:nbin, j] = np.add.reduceat(g, idx)
                out[nbin:, j] = np.add.reduceat(g * df, idx)
            w = 4 / DURATION * np.abs(h) ** 2 / rec.psd[d][:n]
            filters.append(out.astype(np.complex64))
            self.power.append(np.add.reduceat(w, idx))
            self.power_slope.append(np.add.reduceat(w * df, idx))
            self.n_time.append(len(tau))
        self.filters = np.concatenate(filters, axis=1)
        self.n_time = np.array(self.n_time)
        self.offset = np.concatenate([[0], np.cumsum(self.n_time)[:-1]]).astype(np.int64)
        self.gmst = lal.GreenwichMeanSiderealTime(lal.LIGOTimeGPS(rec.tc)) % (2 * np.pi)
        self.response = np.array([np.array(DETECTORS[d].response, float) for d in rec.dets])
        self.location = np.array([DETECTORS[d].location for d in rec.dets])

    def filter(self, chirp, q, s1, s2):
        """<d|h> against arrival time for every detector, and <h|h>, for a face-on source at 1000 Mpc."""
        ratio = self.waveform(chirp, q, s1, s2) / self.reference
        mid, slope = 0.5 * (ratio[1:] + ratio[:-1]), np.diff(ratio) / self.width
        z = (np.concatenate([mid, slope]).astype(np.complex64) @ self.filters).astype(np.complex128)
        norm = np.array(
            [np.sum(p * np.abs(mid) ** 2 + 2 * s * (mid * np.conj(slope)).real) for p, s in zip(self.power, self.power_slope)]
        )
        return z, norm

    def grid(self, x):
        """ln likelihood on the (polarisation, phase) grid, integrated over arrival time and distance."""
        cos_inc, ra, dec = x[4:]
        z, norm = self.filter(*x[:4])
        out = np.empty((N_PSI, N_PHASE))
        _grid(z, norm, self.n_time, self.offset, self.response, self.location, self.gmst, cos_inc, ra, dec, TABLE, out)
        return out

    def lnl(self, x):
        return log_mean(self.grid(x).ravel())


def distance_prior(n=2500, near=10.0, far=5000.0):
    """LVK's prior: uniform in comoving volume and source-frame time."""
    cosmo = FlatLambdaCDM(H0=67.90, Om0=0.3065)
    z = np.linspace(0, 1.2, 6000)
    dl = cosmo.luminosity_distance(z).to_value(u.Mpc)
    dv = cosmo.differential_comoving_volume(z).value
    d = np.linspace(near, far, n)
    zd = np.interp(d, dl, z)
    p = np.interp(zd, z, dv) / (1 + zd) * np.gradient(zd, d)
    return d, p / np.trapezoid(p, d)


LN_NORM = np.linspace(np.log(0.05), np.log(20000), 500)  # table axis 1: ln <h|h> at 1000 Mpc
MATCH = np.arange(-20, 30.001, 0.05)  # table axis 2: <d|h> / sqrt(<h|h>)


def distance_table():
    """ln of the likelihood integrated over distance, minus match^2 / 2."""
    d, p = distance_prior()
    x, w = 1000.0 / d, np.gradient(d) * p
    table = np.empty((len(LN_NORM), len(MATCH)))
    for i, a in enumerate(np.exp(LN_NORM)):
        e = np.outer(MATCH * np.sqrt(a), x) - 0.5 * a * x * x
        m = e.max(1)
        table[i] = m + np.log((np.exp(e - m[:, None]) * w).sum(1)) - np.where(MATCH > 0, MATCH**2 / 2, 0)
    return table


TABLE = distance_table()
T_A0, T_DA, T_U0, T_DU = LN_NORM[0], LN_NORM[1] - LN_NORM[0], MATCH[0], MATCH[1] - MATCH[0]
ROTATE = np.exp(2j * np.pi * np.arange(N_PHASE) / N_PHASE)


@nb.njit(fastmath=True, inline="always")
def _lookup(b, root, i, w, table):
    y = min(max((b / root - T_U0) / T_DU, 0.0), table.shape[1] - 1.001)
    j = int(y)
    v = y - j
    low = (1 - v) * table[i, j] + v * table[i, j + 1]
    high = (1 - v) * table[i + 1, j] + v * table[i + 1, j + 1]
    r = b / root
    return (1 - w) * low + w * high + (r * r / 2 if r > 0 else 0.0)


@nb.njit(fastmath=True)
def _antenna(ra, dec, gmst, response):
    g = gmst - ra
    x = (-np.sin(g), -np.cos(g), 0.0)
    y = (-np.cos(g) * np.sin(dec), np.sin(g) * np.sin(dec), np.cos(dec))
    plus = cross = 0.0
    for i in range(3):
        dx = response[i, 0] * x[0] + response[i, 1] * x[1] + response[i, 2] * x[2]
        dy = response[i, 0] * y[0] + response[i, 1] * y[1] + response[i, 2] * y[2]
        plus += x[i] * dx - y[i] * dy
        cross += x[i] * dy + y[i] * dx
    return plus, cross


@nb.njit(fastmath=True)
def _delay(ra, dec, gmst, place):
    g = gmst - ra
    return -(np.cos(dec) * np.cos(g) * place[0] - np.cos(dec) * np.sin(g) * place[1] + np.sin(dec) * place[2]) / 299792458.0


@nb.njit(fastmath=True)
def _align(series, n_time, offset, response, location, gmst, ra, dec):
    """Bring every detector's filter output to the arrival-time grid of the first one, for one sky position."""
    n0, nd = n_time[0], len(n_time)
    first = _delay(ra, dec, gmst, location[0])
    z = np.zeros((nd, n0), np.complex128)
    pattern = np.empty((nd, 2))
    for d in range(nd):
        pattern[d, 0], pattern[d, 1] = _antenna(ra, dec, gmst, response[d])
        s = (_delay(ra, dec, gmst, location[d]) - first) / STEP + (n_time[d] - 1) // 2 - (n0 - 1) // 2
        i0 = int(np.floor(s))
        w = s - i0
        o = offset[d]
        c0, c1 = -w * (w - 1) * (w - 2) / 6, (w + 1) * (w - 1) * (w - 2) / 2  # cubic interpolation
        c2, c3 = -(w + 1) * w * (w - 2) / 2, (w + 1) * w * (w - 1) / 6
        for t in range(n0):
            j = t + i0
            if 1 <= j <= n_time[d] - 3:
                z[d, t] = c0 * series[o + j - 1] + c1 * series[o + j] + c2 * series[o + j + 1] + c3 * series[o + j + 2]
    return z, pattern


@nb.njit(fastmath=True)
def _project(z, pattern, norm, k, cos_inc, total):
    """Match between data and waveform at every arrival time for polarisation step k. Returns <h|h>."""
    psi = k * np.pi / 2 / N_PSI
    cp, sp = np.cos(2 * psi), np.sin(2 * psi)
    a = 0.0
    total[:] = 0
    for d in range(len(z)):
        plus = pattern[d, 0] * cp + pattern[d, 1] * sp
        cross = pattern[d, 1] * cp - pattern[d, 0] * sp
        q = complex(plus * 0.5 * (1 + cos_inc * cos_inc), -cross * cos_inc)
        a += (q.real**2 + q.imag**2) * norm[d]
        for t in range(len(total)):
            total[t] += q * z[d, t]
    return a


@nb.njit(fastmath=True)
def _grid(series, norm, n_time, offset, response, location, gmst, cos_inc, ra, dec, table, out):
    n0 = n_time[0]
    z, pattern = _align(series, n_time, offset, response, location, gmst, ra, dec)
    total = np.empty(n0, np.complex128)
    match = np.empty(n0)
    for k in range(N_PSI):
        a = _project(z, pattern, norm, k, cos_inc, total)
        root = np.sqrt(a)
        y = min(max((np.log(a) - T_A0) / T_DA, 0.0), table.shape[0] - 1.001)
        i, w = int(y), y - int(y)
        floor = np.abs(total).max() ** 2 - 60 * a  # arrival times below this add nothing
        lo, hi = n0, 0
        for t in range(n0):
            if total[t].real ** 2 + total[t].imag ** 2 > floor:
                lo = min(lo, t)
                hi = t
        for m in range(N_PHASE):
            best = -1e300
            for t in range(lo, hi + 1):
                match[t] = total[t].real * ROTATE[m].real - total[t].imag * ROTATE[m].imag
                best = max(best, match[t])
            top = _lookup(best, root, i, w, table)
            s = 0.0
            for t in range(lo, hi + 1):
                s += np.exp(_lookup(match[t], root, i, w, table) - top)
            out[k, m] = top + np.log(s * STEP / 0.2)


@nb.njit(fastmath=True)
def log_mean(x):
    m = x.max()
    return m + np.log(np.exp(x - m).mean())


@nb.njit(fastmath=True)
def pair_by_twist(first, second):
    """ln likelihood of one shared source for every twist: second wave = first wave x exp(i twist)."""
    m1, m2 = first.max(), second.max()
    e1, e2 = np.exp(first - m1), np.exp(second - m2)
    out = np.empty(N_PHASE)
    for r in range(N_PHASE):
        s = 0.0
        for k in range(N_PSI):
            for m in range(N_PHASE):
                s += e1[k, m] * e2[k, (m + r) % N_PHASE]
        out[r] = m1 + m2 + np.log(s / first.size + 1e-300)
    return out


# ---------------------------------------------------------------- priors on the unit cube

_q = np.linspace(Q_MIN, 1, 4001)  # flat in component masses at fixed chirp mass
_w = _q**-1.2 * (1 + _q) ** 0.4
Q_CDF = np.concatenate([[0], np.cumsum(0.5 * (_w[1:] + _w[:-1]) * np.diff(_q))])
MASS_AREA = (CHIRP_RANGE[1] ** 2 - CHIRP_RANGE[0] ** 2) / 2 * Q_CDF[-1]  # prior area in (m1, m2)
Q_CDF /= Q_CDF[-1]
_s = np.linspace(-SPIN_MAX, SPIN_MAX, 8001)  # spin along the orbit for isotropic spins of uniform size
_w = -np.log(np.maximum(np.abs(_s), 1e-6) / SPIN_MAX) / (2 * SPIN_MAX)
S_CDF = np.concatenate([[0], np.cumsum(0.5 * (_w[1:] + _w[:-1]) * np.diff(_s))])
S_CDF /= S_CDF[-1]
KINSHIP_AREA = 399.0**2 / 2  # the kinship score assumes masses flat between 1 and 400


def to_physical(c):
    c = np.atleast_2d(c)
    lo, hi = CHIRP_RANGE
    return np.column_stack(
        [
            np.sqrt(lo**2 + c[:, 0] * (hi**2 - lo**2)),
            np.interp(c[:, 1], Q_CDF, _q),
            np.interp(c[:, 2], S_CDF, _s),
            np.interp(c[:, 3], S_CDF, _s),
            2 * c[:, 4] - 1,
            2 * np.pi * c[:, 5],
            np.arcsin(2 * c[:, 6] - 1),
        ]
    )


# ---------------------------------------------------------------- sampling

FAST = {}  # the two FastRecordings, filled before worker processes start
TARGET = "any"


def all_values(cube):
    """ln likelihood of recording 1, recording 2 and the pair at every twist."""
    x = to_physical(cube)[0]
    g1, g2 = FAST[1].grid(x), FAST[2].grid(x)
    return np.concatenate([[log_mean(g1.ravel()), log_mean(g2.ravel())], pair_by_twist(g1, g2)])


def target_lnl(cube):
    x = to_physical(cube)[0]
    if TARGET in (1, 2):
        return float(FAST[TARGET].lnl(x))
    v = pair_by_twist(FAST[1].grid(x), FAST[2].grid(x))
    return float(log_mean(v) if TARGET == "any" else v[int(round(TARGET / 360 * N_PHASE)) % N_PHASE])


def _same(cube):
    return cube


def nested(target, procs, seed, n_live, n_eff=1000, limit=600):
    """Posterior samples (on the unit cube) for one recording (1 or 2) or the pair ('any', 0, 90 ...)."""
    global TARGET
    from nautilus import Sampler

    TARGET = target
    s = Sampler(_same, target_lnl, n_dim=7, n_live=n_live, pool=procs, seed=seed)
    done = s.run(verbose=False, n_eff=n_eff, timeout=limit)
    points, ln_w, _ = s.posterior()
    return points, ln_w, s.log_z, bool(done)


@nb.njit(fastmath=True)
def _kernel_density(x, centres, whiten, norm):
    out = np.empty(len(x))
    n = x.shape[1]
    for i in range(len(x)):
        s = 0.0
        for j in range(len(centres)):
            q = 0.0
            for a in range(n):
                v = 0.0
                for b in range(n):
                    v += whiten[a, b] * (x[i, b] - centres[j, b])
                q += v * v
                if q > 60:
                    break
            if q <= 60:
                s += np.exp(-0.5 * q)
        out[i] = s / len(centres) * norm
    return out


class Proposal:
    """Blurred mixture of posterior samples. Broad kernels are mixed in so that no region is left out."""

    def __init__(self, sets, columns, sigma=None, shrink=0.3):
        self.parts = []
        for centres, weight in sets:
            c = centres[:, columns]
            cov = np.diag(np.square(sigma)) if sigma else np.cov(c.T) * shrink**2
            for share, stretch in ((0.75, 1.0), (0.25, 3.0)):
                chol = np.linalg.cholesky(cov * stretch**2)
                norm = 1 / np.prod(np.diag(chol)) / (2 * np.pi) ** (len(columns) / 2)
                self.parts.append((c, weight * share, chol, np.linalg.inv(chol), norm))
        self.weights = np.array([p[1] for p in self.parts])
        self.weights /= self.weights.sum()

    def draw(self, n, rng):
        pick = rng.choice(len(self.parts), n, p=self.weights)
        x = np.empty((n, self.parts[0][0].shape[1]))
        for i, (c, _, chol, _, _) in enumerate(self.parts):
            m = pick == i
            x[m] = c[rng.integers(len(c), size=m.sum())] + rng.standard_normal((m.sum(), x.shape[1])) @ chol.T
        density = sum(w * _kernel_density(x, p[0], p[3], p[4]) for w, p in zip(self.weights, self.parts))
        return x, density


def importance(posteriors, n, procs, seed):
    """Evidences for recording 1, recording 2 and all twists, with errors and effective sample sizes."""
    rng = np.random.default_rng(seed)
    share = {1: 0.2, 2: 0.2, "any": 0.3, 0: 0.15, 90: 0.15}
    sets = []
    for key, (points, ln_w, *_) in posteriors.items():
        w = np.exp(ln_w - ln_w.max())
        sets.append((points[rng.choice(len(w), 1500, p=w / w.sum())], share[key]))
    masses, q1 = Proposal(sets, [0, 1, 2, 3]).draw(n, rng)
    place, q2 = Proposal(sets, [4, 5, 6], sigma=(0.03, 0.008, 0.012)).draw(n, rng)
    cube = np.hstack([masses, place])
    inside = ((cube > 0) & (cube < 1)).all(1)
    with mp.get_context("fork").Pool(procs) as pool:
        lnl = np.array(pool.map(all_values, cube[inside], chunksize=100))
    ln_w = lnl - np.log(q1 * q2)[inside][:, None]
    top = ln_w.max(0)
    w = np.exp(ln_w - top)
    mean = w.sum(0) / n
    error = np.sqrt((np.square(w).sum(0) / n - mean**2) / n) / mean
    return top + np.log(mean), error, w.sum(0) ** 2 / np.square(w).sum(0)


def report(posteriors, result, out_dir, name, draws, procs, seed):
    """Measure the evidences, then write and print coherence ratios and the twist distribution."""
    ln_z, error, ess = importance(posteriors, draws, procs, seed)
    to_flat = np.log(KINSHIP_AREA / MASS_AREA)
    log10_c = (ln_z[2:] - ln_z[0] - ln_z[1] + to_flat) / np.log(10)
    p = np.exp(ln_z[2:] - ln_z[2:].max())
    p /= p.sum()
    degrees = 360 * np.arange(N_PHASE) / N_PHASE
    result.update(
        ln_z=dict(first=ln_z[0], second=ln_z[1], pair_mean_over_twists=log_mean(ln_z[2:])),
        nested_ln_z={str(k): float(v[2]) for k, v in posteriors.items()},
        log10_c={str(int(d)): log10_c[int(d / 360 * N_PHASE)] for d in (0, 90, 180, 270)},
        log10_c_error={str(int(d)): error[2 + int(d / 360 * N_PHASE)] / np.log(10) for d in (0, 90, 180, 270)},
        log10_c_any_twist=float(np.log10(np.mean(10**log10_c))),
        effective_samples=dict(
            first=ess[0], second=ess[1], **{str(int(d)): ess[2 + int(d / 360 * N_PHASE)] for d in (0, 90, 180, 270)}
        ),
        twist_deg=degrees.tolist(),
        twist_probability=p.tolist(),
    )
    os.makedirs(out_dir, exist_ok=True)
    json.dump(result, open(os.path.join(out_dir, f"joint_{name}.json"), "w"), indent=1, default=float)
    np.savez(
        os.path.join(out_dir, f"joint_{name}.npz"),
        **{f"{part}_{k}": v for k, (x, w, *_) in posteriors.items() for part, v in (("x", to_physical(x)), ("lnw", w))},
    )
    print("log10 C for twists 0, 90, 180, 270:", {k: round(float(v), 2) for k, v in result["log10_c"].items()})
    c = np.cumsum(p)
    low, mid, high = (degrees[min(np.searchsorted(c, q), N_PHASE - 1)] for q in (0.005, 0.5, 0.995))
    print(f"twist the data ask for: median {mid:.0f}, 99% between {low:.0f} and {high:.0f} degrees")


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("pe1"), a.add_argument("strain1"), a.add_argument("pe2"), a.add_argument("strain2"), a.add_argument("out")
    a.add_argument("--planted", type=int), a.add_argument("--twist", type=float, default=90.0)
    a.add_argument("--snr", type=float, nargs=2, default=(11.5, 13.6))
    a.add_argument("--procs", type=int, default=4), a.add_argument("--draws", type=int, default=40000)
    a.add_argument("--seed", type=int, default=1), a.add_argument("--live", type=int, default=400)
    a = a.parse_args()
    clock = time.time()
    rec = {1: Recording(a.pe1, a.strain1), 2: Recording(a.pe2, a.strain2)}
    result = {}
    if a.planted is not None:
        source = plant_twin(rec, a.planted, a.twist, a.snr)
        result["planted"] = dict(seed=a.planted, twist_deg=a.twist, source=source)
    FAST.update({k: FastRecording(r) for k, r in rec.items()})
    posteriors = {}
    for target in (1, 2, "any", 0, 90):
        posteriors[target] = nested(target, a.procs, a.seed, a.live)
        _, _, ln_z, done = posteriors[target]
        print(f"nested sampling, target {target}: ln Z {ln_z:.2f}, finished {done}, {time.time() - clock:.0f} s", flush=True)
    name = "real" if a.planted is None else f"planted_{a.planted}_{a.twist:.0f}"
    report(posteriors, result, a.out, name, a.draws, a.procs, a.seed)
    print(f"{time.time() - clock:.0f} s")


if __name__ == "__main__":
    main()
