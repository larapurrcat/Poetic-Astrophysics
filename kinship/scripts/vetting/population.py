"""How common mergers are: LVK's GWTC-6.0 default population model, seen from Earth.

Reads DefaultBBHs_Baseline_VarCut1.h5 from the GWTC-6.0 population release (Zenodo 25102420).
Rates are per Gpc^3 and year; masses in solar masses; distances in Mpc.
"""

import h5py
import numpy as np

from lenses import LUMINOSITY, SHELL, Z

SHELL_GPC = SHELL / 1e9
DISTANCE_SLOPE = np.gradient(LUMINOSITY, Z)


def distance_prior_shape(d):
    """LVK's distance prior (uniform in comoving volume and source-frame time), not normalised."""
    return np.interp(d, LUMINOSITY, SHELL_GPC / (1 + Z) / DISTANCE_SLOPE)


def _taper(m, low, width):
    x = m - low
    out = np.where(x >= width, 1.0, 0.0)
    k = (x > 0) & (x < width)
    out[k] = 1 / (np.exp(np.clip(width / x[k] + width / (x[k] - width), -700, 700)) + 1)
    return out


class Population:
    """One posterior draw of the LVK model. draw=None takes the draw with the median likelihood."""

    def __init__(self, path, draw=None, rate_peak=None, use_spins=True):
        with h5py.File(path) as f:
            names = [n.decode() if isinstance(n, bytes) else n for n in f.attrs["hyperparameters"]]
            h = dict(zip(names, f["posterior/hyperparameter_samples"][:].T))
            if draw is None:
                order = np.argsort(h["log_likelihood"])
                draw = int(order[len(order) // 2])
            g = f["posterior/rates_on_grids"]
            self.m, rate = g["mass_1/positions"][0], g["mass_1/rates"][draw]
            self.size = self._density(g["a_1/positions"][0], g["a_1/rates"][draw])
            self.tilt = self._density(g["cos_tilt_1/positions"][0], g["cos_tilt_1/rates"][draw])
        self.draws = len(h["rate"])
        self.beta, self.low, self.width = h["beta"][draw], h["mlow_2"][draw], h["delta_m_2"][draw]
        self.growth, self.rate_peak, self.use_spins = h["lamb"][draw], rate_peak, use_spins
        self.rate = rate / np.trapezoid(rate, self.m) * h["rate"][draw]  # dR/dm1 today
        self.m1 = np.geomspace(3, self.m[-1], 800)
        self.norm = np.full(800, np.inf)
        for i, x in enumerate(self.m1):
            if x > self.low + 0.01:
                y = np.linspace(self.low + 1e-3, x, 400)
                self.norm[i] = np.trapezoid((y / x) ** self.beta * _taper(y, self.low, self.width), y)

    @staticmethod
    def _density(x, p):
        return x, p / np.trapezoid(p, x)

    def masses(self, m1, m2):
        """dR / dm1 dm2 today, source-frame masses."""
        p = np.where(m2 <= m1, (m2 / m1) ** self.beta, 0) * _taper(np.asarray(m2, float), self.low, self.width)
        return np.interp(m1, self.m, self.rate, left=0, right=0) * p / np.interp(m1, self.m1, self.norm)

    def evolution(self, z):
        """Merger rate at redshift z over the rate today; optionally turning over at rate_peak."""
        f = (1 + z) ** self.growth
        if self.rate_peak is not None:
            k = self.growth + 3.4
            f = f / (1 + ((1 + z) / (1 + self.rate_peak)) ** k) * (1 + (1 / (1 + self.rate_peak)) ** k)
        return f

    def spins(self, a1, a2, cos1, cos2):
        """Population spin density over LVK's prior (flat sizes up to 0.99, isotropic directions)."""
        if not self.use_spins:
            return np.ones(len(a1))
        size = lambda a: np.interp(a, *self.size) * 0.99
        tilt = lambda c: np.interp(c, *self.tilt) * 2
        return size(a1) * size(a2) * tilt(cos1) * tilt(cos2)

    def aligned_spin(self):
        """The same ratio for one spin component along the orbit."""
        r = np.random.default_rng(0)
        cdf = lambda x, p: np.concatenate([[0], np.cumsum(0.5 * (p[1:] + p[:-1]) * np.diff(x))])
        a = np.interp(r.random(400000), cdf(*self.size), self.size[0])
        c = np.interp(r.random(400000), cdf(*self.tilt), self.tilt[0])
        h, e = np.histogram(a * c, np.linspace(-1, 1, 81), density=True)
        mid = 0.5 * (e[1:] + e[:-1])
        ratio = h / np.maximum(-np.log(np.abs(mid) / 0.99) / (2 * 0.99), 1e-3)
        return lambda s: np.interp(s, mid, ratio) if self.use_spins else np.ones(np.shape(s))

    def observed(self, m1z, m2z, d):
        """Mergers per year, per detector-frame mass^2 and per Mpc of luminosity distance, without lensing."""
        z = np.interp(d, LUMINOSITY, Z)
        volume = np.interp(z, Z, SHELL_GPC) / np.interp(z, Z, DISTANCE_SLOPE)
        return self.masses(m1z / (1 + z), m2z / (1 + z)) / (1 + z) ** 3 * self.evolution(z) * volume
