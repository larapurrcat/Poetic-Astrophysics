"""How many second copies of a merger should there be, at which time gap and how loud?

Uses the simulated galaxy lenses (vetting/lenses.py) and LVK's population model (vetting/population.py). A merger that
looks far away and heavy is more likely to be a magnified copy than one that is nearby and common.

  python rates.py LIBRARY.npz POPULATION.h5 SAMPLES_DIR provable_twins.csv OUT.csv
      expected number of copies per target: all of them, those LVK would list, and those too faint for a sure detection
"""

import argparse
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numba as nb
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", "vetting"), os.path.join(HERE, "..")]

import odds as vetting
from lenses import LUMINOSITY, Z, Library
from population import SHELL_GPC, Population, distance_prior_shape

import match

GAPS, REDSHIFTS = vetting.GAPS, vetting.REDSHIFTS
MU0, D_MU, N_MU = vetting.MU0, vetting.D_MU, vetting.N_MU


class OneTurn:
    """The image pairs of the library whose second wave is turned by a given number of quarter cycles."""

    def __init__(self, library, turn):
        self.library, self.keep = library, library.turn == turn
        self.mu1, self.mu2 = library.mu1, library.mu2

    def per_source_and_day(self, z, gap):
        return self.library.per_source_and_day(z, gap) * self.keep


@nb.njit(fastmath=True)
def _rate(d_target, d_copy, table, w, a, target_first, rate, ln_dl, dz, out):
    """Pairs per unit ln(distance of the copy) and per Mpc of the target's distance, summed over source redshift."""
    for k in range(len(d_target)):
        for j in range(d_copy.shape[1]):
            r = 0.0
            for z in range(len(ln_dl)):
                u = (2 * (ln_dl[z] - np.log(d_target[k])) - MU0) / D_MU
                v = (2 * (ln_dl[z] - np.log(d_copy[k, j])) - MU0) / D_MU
                if not target_first:
                    u, v = v, u
                if u < 0 or v < 0 or u >= N_MU - 1 or v >= N_MU - 1:
                    continue
                i, m = int(u), int(v)
                p, q = u - i, v - m
                f = 0.0
                for c, share in ((a, 1 - w), (a + 1, w)):
                    t = table[c, z]
                    f += share * (
                        (1 - p) * ((1 - q) * t[i, m] + q * t[i, m + 1])
                        + p * ((1 - q) * t[i + 1, m] + q * t[i + 1, m + 1])
                    )
                r += f * rate[k, z] * dz[z]
            out[k, j] = r * 4 / d_target[k]


class CopyRate:
    """Expected copies per day of gap and per unit ln(loudness) for every posterior sample of a target."""

    def __init__(self, library, population):
        self.pop, kept = Population(population), library + ".by_turn.npy"
        if not os.path.exists(kept):
            lib = Library(library)
            np.save(kept, np.array([vetting.lens_table(OneTurn(lib, turn)) for turn in (0, 1)]))
        self.tables = np.load(kept)
        self.ln_dl, self.dz = np.log(np.interp(REDSHIFTS, Z, LUMINOSITY)), np.gradient(REDSHIFTS)
        self.source = np.interp(REDSHIFTS, Z, SHELL_GPC) / (1 + REDSHIFTS) ** 3 * self.pop.evolution(REDSHIFTS)

    def attach(self, target, path):
        """Everything about one target that does not depend on the time gap."""
        z = np.load(path)
        tilt = lambda k: z[f"cos_tilt_{k}"] if f"cos_tilt_{k}" in z.files else np.cos(z[f"tilt_{k}"])
        spins = self.pop.spins(z["a_1"], z["a_2"], tilt(1), tilt(2))
        d = z["luminosity_distance"].astype(float)
        m1, m2 = np.maximum(z["mass_1"], z["mass_2"]).astype(float), np.minimum(z["mass_1"], z["mass_2"]).astype(float)
        prior = distance_prior_shape(d)
        alone = np.mean(self.pop.observed(m1, m2, d) * spins / prior)
        k = target.rows
        rate = np.array([self.pop.masses(m1[k] / (1 + x), m2[k] / (1 + x)) for x in REDSHIFTS]).T * self.source
        target.copy_info = d[k], rate, spins[k] / prior[k] / alone, alone

    def prior(self, target, gap):
        """gap in days, positive if the copy comes later. Shape: turn, sample, loudness step."""
        d, rate, weight, alone = target.copy_info
        at = np.log(max(abs(gap), GAPS[0]) / GAPS[0]) / np.log(GAPS[1] / GAPS[0])
        a = max(0, min(int(at), len(GAPS) - 2))
        out = np.empty((2, len(d), len(match.LN_A)))
        for turn in (0, 1):
            _rate(d, d[:, None] / np.exp(match.LN_A), self.tables[turn], at - a, a, gap > 0, rate, self.ln_dl, self.dz, out[turn])
        return out * weight[None, :, None]


def visible(target, rng, turns=24):
    """Loudness (signal-to-noise) of the target's samples at random sidereal times, with typical O4 noise."""
    w = 4 / target.duration / match.typical_noise(target.f)
    g = (target.basis.conj() * w) @ target.basis.T
    c = target.coef
    cg = c.conj() @ g
    pp, cc = (np.einsum("kj,kj->k", cg[:, p], c[:, p]).real for p in (0, 1))
    pc = np.einsum("kj,kj->k", cg[:, 0], c[:, 1]).real
    out = []
    for gmst in rng.uniform(0, 2 * np.pi, turns):
        f, _ = target.antenna(gmst)
        out.append(np.sum(f[..., 0] ** 2 * pp[:, None] + f[..., 1] ** 2 * cc[:, None] + 2 * f[..., 0] * f[..., 1] * pc[:, None], 1))
    return np.sqrt(np.array(out))


def main(a):
    model = CopyRate(a.library, a.population)
    names = pd.read_csv(a.targets).query("log10_odds_1_day > -2").event
    rng, rows = np.random.default_rng(0), []
    edges = np.geomspace(0.01, 100, 25)
    for name in names:
        path = os.path.join(a.samples, name + ".npz")
        t = match.Target(path, n=200)
        model.attach(t, path)
        snr = visible(t, rng)  # sidereal time, sample
        step = match.LN_A[1] - match.LN_A[0]
        total = listed = faint = near = 0.0
        for lo, hi in zip(edges[:-1], edges[1:]):
            gap = np.sqrt(lo * hi)
            for sign in (1, -1):
                p = model.prior(t, sign * gap).sum(0) * step * (hi - lo)  # sample, loudness
                loud = snr[:, :, None] * np.exp(match.LN_A)
                total += p.sum(1).mean()
                listed += (p * (loud > a.listed)).sum(2).mean()
                f = (p * ((loud > a.listed) & (loud < a.sure))).sum(2).mean()
                faint += f
                near += f * (hi <= 3.2)
        rows.append((name, np.median(snr), total, listed, faint, near))
        print(name, *(f"{v:.3g}" for v in rows[-1][1:]), flush=True)
    r = pd.DataFrame(rows, columns="event typical_snr copies listed faint faint_within_3_days".split())
    r.to_csv(a.out, index=False)
    print(r[["copies", "listed", "faint", "faint_within_3_days"]].sum())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in "library population samples targets out".split():
        p.add_argument(name)
    p.add_argument("--listed", type=float, default=8.0, help="signal-to-noise from which LVK lists a signal")
    p.add_argument("--sure", type=float, default=10.0, help="signal-to-noise from which a merger is in the main catalog")
    main(p.parse_args())
