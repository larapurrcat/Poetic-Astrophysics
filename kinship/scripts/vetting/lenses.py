"""Simulated galaxy lenses: elliptical galaxies with outside shear in front of distant mergers.

Lens galaxies follow the observed velocity-dispersion function of early-type galaxies (Choi, Park & Vogeley 2007),
with random flattening and shear. The library holds every pair of images of 3 million lens systems in units of the
Einstein radius; real sizes and time delays are attached afterwards for any source redshift, because they scale
with the velocity dispersion and the distances.

  python lenses.py library LIBRARY.npz [--systems 3e6]     build the library (about 2 minutes on 4 cores)
  python lenses.py test LIBRARY.npz                        compare with known results
"""

import argparse
import multiprocessing as mp

import numba as nb
import numpy as np
from astropy.cosmology import FlatLambdaCDM
from scipy.special import gamma

COSMO = FlatLambdaCDM(H0=67.90, Om0=0.3065)
C_KMS, MPC_KM, DAY = 299792.458, 3.0856775814913673e19, 86400.0
PHI, SIGMA_STAR, ALPHA, BETA = 8.0e-3 * 0.679**3, 161.0, 2.32, 2.67  # Mpc^-3, km/s
SOURCE_RADIUS = 2.0  # sources are placed within two Einstein radii of the lens

Z = np.linspace(1e-4, 6, 6001)
COMOVING = COSMO.comoving_distance(Z).value  # Mpc
LUMINOSITY = (1 + Z) * COMOVING
SHELL = 4 * np.pi * COMOVING**2 * C_KMS / 67.90 / COSMO.efunc(Z)  # comoving volume per unit redshift, Mpc^3


def comoving(z):
    return np.interp(z, Z, COMOVING)


# ---------------------------------------------------------------- one lens


@nb.njit
def deflection(phi, q):
    """Singular isothermal ellipsoid, in Einstein radii (Kormann et al. 1994)."""
    f = np.sqrt(1 - q * q)
    n = np.sqrt(q) / f
    return n * np.arcsinh(f / q * np.cos(phi)), n * np.arcsin(f * np.sin(phi))


@nb.njit
def _ray(phi, q, a, b, c, det, bx, by):
    """Along a fixed direction the lens equation is linear in radius: returns (mismatch in angle, radius)."""
    ax, ay = deflection(phi, q)
    vx, vy = bx + ax, by + ay
    x, y = (c * vx - b * vy) / det, (-b * vx + a * vy) / det
    return x * np.sin(phi) - y * np.cos(phi), x * np.cos(phi) + y * np.sin(phi)


@nb.njit
def images(q, g1, g2, bx, by, magnification, kind, delay, steps=360):
    """All images of a source at (bx, by). kind: 0 minimum, 1 saddle, 2 maximum of the arrival time."""
    a, b, c = 1 - g1, -g2, 1 + g1
    det = a * c - b * b
    n = 0
    p0 = 1e-7
    f0, _ = _ray(p0, q, a, b, c, det, bx, by)
    for k in range(1, steps + 1):
        p1 = 1e-7 + 2 * np.pi * k / steps
        f1, _ = _ray(p1, q, a, b, c, det, bx, by)
        if f0 * f1 < 0:
            lo, hi, flo = p0, p1, f0
            for _ in range(45):
                mid = 0.5 * (lo + hi)
                fm, _ = _ray(mid, q, a, b, c, det, bx, by)
                if flo * fm <= 0:
                    hi = mid
                else:
                    lo, flo = mid, fm
            phi = 0.5 * (lo + hi)
            _, r = _ray(phi, q, a, b, c, det, bx, by)
            if r > 1e-9 and n < 8:
                cs, sn = np.cos(phi), np.sin(phi)
                k2 = np.sqrt(q) / np.sqrt(cs * cs + q * q * sn * sn) / r  # twice the convergence
                a11, a22, a12 = a - k2 * sn * sn, c - k2 * cs * cs, b + k2 * sn * cs
                d = a11 * a22 - a12 * a12
                ax, ay = deflection(phi, q)
                x, y = r * cs, r * sn
                magnification[n] = 1 / d
                kind[n] = 1 if d < 0 else (0 if a11 + a22 > 0 else 2)
                delay[n] = (
                    0.5 * ((x - bx) ** 2 + (y - by) ** 2) - (x * ax + y * ay) - 0.5 * (g1 * (x * x - y * y) + 2 * g2 * x * y)
                )
                n += 1
        p0, f0 = p1, f1
    return n


@nb.njit
def solve(q, g1, g2, bx, by, out):
    """out[system, image in order of arrival] = magnification, delay in units of theta_E^2, kind"""
    m, t, k = np.empty(8), np.empty(8), np.empty(8)
    for i in range(len(q)):
        n = images(q[i], g1[i], g2[i], bx[i], by[i], m, k, t)
        order = np.argsort(t[:n])
        for j in range(min(n, 5)):
            out[i, j] = m[order[j]], t[order[j]], k[order[j]]


# ---------------------------------------------------------------- library


def velocity_function(s):
    """Number of early-type galaxies per Mpc^3 and km/s."""
    return PHI * (s / SIGMA_STAR) ** ALPHA * np.exp(-((s / SIGMA_STAR) ** BETA)) * BETA / gamma(ALPHA / BETA) / s


def _systems(job):
    seed, n = job
    rng = np.random.default_rng(seed)
    grid = np.linspace(40, 450, 4000)
    w = velocity_function(grid) * grid**4  # a lens catches sources in proportion to theta_E^2, that is sigma^4
    sigma = rng.choice(grid, n, p=w / w.sum())
    width = np.maximum(0.38 - 5.7e-4 * sigma, 0.05)  # flattening as in Collett (2015)
    q = 1 - rng.rayleigh(width)
    while (bad := (q < 0.2) | (q > 0.999)).any():
        q[bad] = 1 - rng.rayleigh(width[bad])
    g1, g2 = rng.normal(0, 0.05 / np.sqrt(2), (2, n))
    r, p = SOURCE_RADIUS * np.sqrt(rng.random(n)), 2 * np.pi * rng.random(n)
    out = np.full((n, 5, 3), np.nan)
    solve(q, g1, g2, r * np.cos(p), r * np.sin(p), out)
    keep = np.isfinite(out[:, 1, 0])
    return out[keep].astype(np.float32), sigma[keep].astype(np.float32)


def build(path, systems, procs):
    with mp.get_context("fork").Pool(procs) as pool:
        parts = pool.map(_systems, [(1000 + i, 20000) for i in range(int(systems) // 20000)])
    np.savez(path, images=np.concatenate([p[0] for p in parts]), sigma=np.concatenate([p[1] for p in parts]), n=int(systems))


class Library:
    """Every pair (earlier image, later image) of the simulated systems."""

    def __init__(self, path):
        z = np.load(path)
        self.images, sigma, self.n = z["images"], z["sigma"], int(z["n"])
        cols = []
        for a in range(4):
            for b in range(a + 1, 4):
                k = np.isfinite(self.images[:, b, 0])
                i, s = self.images[k], np.where(k)[0]
                cols.append(
                    np.column_stack(
                        [
                            np.abs(i[:, a, 0]),
                            np.abs(i[:, b, 0]),
                            i[:, b, 1] - i[:, a, 1],
                            i[:, a, 2],
                            i[:, b, 2],
                            sigma[k],
                            s,
                            0 * s + a,
                            0 * s + b,
                        ]
                    )
                )
        p = np.concatenate(cols)
        self.mu1, self.mu2, self.delay, self.kind1, self.kind2, self.sigma = p[:, :6].T
        self.system, self.image1, self.image2 = p[:, 6:].T.astype(int)
        self.turn = np.round(self.kind2 - self.kind1).astype(int)  # quarter turns of the second wave against the first
        self.ln_scale = np.log(np.maximum(self.delay, 1e-12)) + 4 * np.log(self.sigma)

    def thin(self, step):
        """Every step-th pair, for quick curves."""
        import copy

        t = copy.copy(self)
        for name in ("mu1", "mu2", "delay", "kind1", "kind2", "sigma", "system", "image1", "image2", "turn", "ln_scale"):
            setattr(t, name, getattr(self, name)[::step])
        return t

    def _along_the_way(self, z_source):
        """Lens redshift grid: volume x (distance ratio)^2 weight, and delay scale in days per (km/s)^4."""
        ds = comoving(z_source)
        z = np.linspace(1e-3, z_source - 1e-3, 300)
        ratio = (ds - comoving(z)) / ds
        weight = np.interp(z, Z, SHELL) * ratio**2 * (z[1] - z[0])
        return weight, comoving(z) * ratio * MPC_KM / C_KMS / DAY * (4 * np.pi / C_KMS**2) ** 2

    def _norm(self):
        s = np.linspace(40, 450, 2000)
        strength = np.trapezoid(velocity_function(s) * (4 * np.pi * (s / C_KMS) ** 2) ** 2, s)
        return strength * SOURCE_RADIUS**2 / 4 / self.n

    def per_source(self, z_source):
        """Expected number of image pairs per merger at this redshift, per library pair."""
        return self._norm() * self._along_the_way(z_source)[0].sum()

    def per_source_and_day(self, z_source, gap, width=0.1):
        """The same per day of time gap at `gap` days, for every library pair."""
        weight, scale = self._along_the_way(z_source)
        t = np.linspace(np.log(scale[scale > 0].min()) - 1, np.log(scale.max()) + 1, 1500)
        density = np.zeros_like(t)
        for f, w in zip(scale, weight):
            density += w * np.exp(-0.5 * ((t - np.log(f)) / width) ** 2)
        density /= np.sqrt(2 * np.pi) * width
        return self._norm() * np.interp(np.log(gap) - self.ln_scale, t, density, left=0, right=0) / gap


def test(path):
    q, x, y, h = 0.7, 0.8, 0.5, 1e-5
    d = lambda x, y: np.array(deflection(np.arctan2(y, x) % (2 * np.pi), q))
    div = (d(x + h, y)[0] - d(x - h, y)[0] + d(x, y + h)[1] - d(x, y - h)[1]) / (2 * h)
    print(f"divergence of the deflection {div:.6f}, twice the convergence {np.sqrt(q) / np.sqrt(x * x + q * q * y * y):.6f}")
    m, k, t = np.empty(8), np.empty(8), np.empty(8)
    n = images(0.9999, 0.0, 0.0, 0.3, 0.0001, m, k, t)
    print(
        f"round lens, source at 0.3: magnifications {np.sort(np.abs(m[:n])).round(3)} (expected {1 / 0.3 - 1:.3f}, {1 / 0.3 + 1:.3f}), delay {np.ptp(t[:n]):.4f} (expected 0.6)"
    )
    lib = Library(path)
    for z in (0.3, 0.5, 1.0, 2.0):
        multiple = lib.per_source(z) * len(lib.images)
        print(
            f"source at z={z}: chance of several images {multiple:.2e}; compact formula 4.17e-6 (Dc/Gpc)^3 gives {4.17e-6 * (comoving(z) / 1e3) ** 3:.2e}"
        )
    names = {0: "minimum", 1: "saddle", 2: "maximum"}
    pairs, counts = np.unique(np.column_stack([lib.kind1, lib.kind2]).astype(int), axis=0, return_counts=True)
    for (a, b), c in zip(pairs, counts):
        print(f"first image {names[a]}, second {names[b]}: {c} pairs, second wave turned by {(b - a) * 90} degrees")


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("job", choices=("library", "test")), a.add_argument("path")
    a.add_argument("--systems", type=float, default=3e6), a.add_argument("--procs", type=int, default=4)
    a = a.parse_args()
    build(a.path, a.systems, a.procs) if a.job == "library" else test(a.path)
