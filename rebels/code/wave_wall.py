"""Compare a recording with a whole wall of computed waves at once.

measure.py needs half an hour for one merger. This needs a fraction of a second, because the wall is built only once:
tens of thousands of black hole pairs with spins along the orbit (IMRPhenomXAS), whitened like the recording and squeezed
into a few dozen building blocks (singular value decomposition). Slide the blocks along the recording, mix them back
together, and you know how well every wave on the wall fits.

Left out on purpose: wobbling orbits, higher notes, and the comparison of arrival times and phases between detectors. So
this is a yardstick for measuring many mergers in exactly the same way (false_alarm_test.py, oval_test.py,
one_at_a_time.py), not a replacement for measure.py.

    rec = Recording(RAW_DIR, "GW241110_124123", "HL", {"H": 20, "L": 30})
    wall = Wall(rec, *pairs_like(rec, dict(mchirp=11.35, q=0.5, s1z=-0.3, s2z=-0.3), loudness=10.5, rng=rng))
    fit = wall.fit(rec.cut(1415277701.6666))
"""
import os, pathlib
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(k, "1")
import numpy as np
import lal, lalsimulation as ls
from gwpy.timeseries import TimeSeries

RATE, SECONDS, MERGER_AT = 2048, 16, 12          # samples per second and length of a cut, and where the merger sits in it
TOP = 640.0                                      # highest note (Hz); these pairs have merged by then
STEP = 1 / 4096                                  # how finely we slide the waves along the recording (s)
F = np.arange(0, TOP, 1 / SECONDS)


def component_masses(mchirp, q):
    m1 = mchirp * (1 + q) ** 0.2 / q ** 0.6
    return m1, q * m1


def wave(f, mchirp, q, s1z, s2z):
    """The main note (2, 2) of a circular pair with spins along the orbit, merging at time zero."""
    m1, m2 = component_masses(mchirp, q)
    s = lal.CreateREAL8Sequence(len(f)); s.data = f
    return ls.SimIMRPhenomXASFrequencySequence(s, m1 * lal.MSUN_SI, m2 * lal.MSUN_SI, s1z, s2z, 1e8 * lal.PC_SI, 0.0, 50.0,
                                               lal.CreateDict()).data.data


class Recording:
    """4096 s of public strain, whitened with the noise curve measured from the same 4096 s."""

    def __init__(self, raw, event, dets, lowest, muted=None):
        self.dets, self.start, self.white, self.filter = dets, {}, {}, {}
        for d in dets:
            x = TimeSeries.read(pathlib.Path(raw, event, f"{d}_{event}.hdf5"))
            assert np.isfinite(x.value).all(), f"{d} has gaps"
            asd = x.asd(32, overlap=16, method="median", window="hann")
            n, dt = len(x), x.dt.value
            edge = np.minimum(np.arange(n), np.arange(n)[::-1]) * dt / 8
            strain = np.fft.rfft(x.value * np.sin(np.pi / 2 * edge.clip(0, 1)) ** 2) * dt
            f = np.fft.rfftfreq(n, dt)
            half = np.searchsorted(f, RATE / 2) + 1

            def whiten(f):
                up = np.sin(np.pi / 2 * (f - lowest[d]).clip(0, 1)) ** 2          # fades in over 1 Hz
                if muted:
                    up = up * ((f < muted[0]) | (f >= muted[1]))
                return up / np.interp(f, asd.frequencies.value, asd.value)
            self.white[d] = np.fft.irfft(strain[:half] * whiten(f[:half])) * RATE
            self.start[d], self.filter[d] = x.t0.value, whiten(F)

    def cut(self, gps):
        """The whitened notes of the 16 s around a time, one row per detector."""
        out = []
        for d in self.dets:
            i = int(round((gps - MERGER_AT - self.start[d]) * RATE))
            rest = gps - MERGER_AT - self.start[d] - i / RATE
            x = np.fft.rfft(self.white[d][i:i + SECONDS * RATE])[:len(F)] / RATE
            out.append(x * np.exp(2j * np.pi * F * rest))
        return np.array(out)

    def add(self, strain):
        """A computed wave (one row per detector, merger near time zero) as it would appear in a cut."""
        return strain * np.array([self.filter[d] for d in self.dets]) * np.exp(-2j * np.pi * F * MERGER_AT)


def spread_of_phase(f, power, a, b):
    """How much two waves drift apart (radians squared), once we allow a different arrival time and starting phase."""
    d = np.unwrap(np.angle(a * np.conj(b)))
    X = np.stack([np.ones_like(f), f - np.sum(power * f)])
    c = np.linalg.solve(X * power @ X.T, X @ (power * d))
    return np.sum(power * (d - c @ X) ** 2)


def pairs_like(rec, ref, loudness, rng, n=30000, keep=20.0, width=0.10, steps=17, chi_range=(-1, 1)):
    """Pairs drawn from LVK's starting assumptions that sound enough like REF to matter.

    Every mass equally likely as seen on Earth, spin sizes up to 0.99 equally likely, spin directions random. For each
    mass ratio and pair of spins there is one chirp mass that sounds most like REF. We take STEPS values around it,
    WIDTH suns to either side, and drop pairs that fit worse than REF by more than KEEP in ln likelihood even then.
    """
    q = np.linspace(0.05, 1, 4000)
    p = q ** -1.2 * (1 + q) ** 0.4
    q = np.interp(rng.random(n), np.cumsum(p) / p.sum(), q)
    s1, s2 = (0.99 * rng.random(n) * rng.uniform(-1, 1, n) for _ in "12")
    chi = (s1 + q * s2) / (1 + q)
    ok = (chi > chi_range[0]) & (chi < chi_range[1])
    q, s1, s2 = q[ok], s1[ok], s2[ok]
    f = F[(F >= min(20, F[1])) & (F < 400)][::8]
    f = f[f >= 20]
    h0 = wave(f, ref["mchirp"], ref["q"], ref["s1z"], ref["s2z"])
    power = np.abs(h0) ** 2 * sum(np.interp(f, F, rec.filter[d]) ** 2 for d in rec.dets)
    power /= power.sum()
    best, loss = np.zeros(len(q)), np.zeros(len(q))
    for i in range(len(q)):                                 # the misfit is close to a parabola in mchirp^(-5/3)
        x = ref["mchirp"] ** (-5 / 3)
        for step in (0.02, 0.004, 0.001):
            miss = [spread_of_phase(f, power, wave(f, (x * (1 + k * step)) ** -0.6, q[i], s1[i], s2[i]), h0) for k in (-1, 0, 1)]
            bend = miss[0] + miss[2] - 2 * miss[1]
            x *= 1 + step * float(np.clip((miss[0] - miss[2]) / (2 * bend), -4, 4)) if bend > 0 else 1
            if min(miss) * loudness ** 2 / 2 > 30 * keep:
                break
        best[i], loss[i] = x ** -0.6, loudness ** 2 / 2 * max(miss[1] - (miss[0] - miss[2]) ** 2 / (8 * bend), 0) if bend > 0 else np.inf
    near = loss < keep
    grid = np.linspace(-width, width, steps)
    m = (best[near, None] + grid).ravel()
    again = lambda x: np.repeat(x[near], steps)
    return m, again(q), again(s1), again(s2)


class Wall:
    def __init__(self, rec, mchirp, q, s1z, s2z, make=None, tolerance=1e-5, training=1500, seed=0):
        """MAKE(i) gives wave number i at the notes F (from 20 Hz up); the default is a circular pair."""
        self.rec, self.mchirp, self.q, self.s1z, self.s2z = rec, mchirp, q, s1z, s2z
        self.chi = (s1z + q * s2z) / (1 + q)
        self.prior = mchirp                                    # q and the spins were drawn from the prior already
        n, on = len(q), F >= 19
        w = np.array([rec.filter[d] for d in rec.dets])
        both = np.sqrt((w ** 2).sum(0))
        make = make or (lambda i: wave(F[on], mchirp[i], q[i], s1z[i], s2z[i]))

        def batch(ids):
            out = np.zeros((len(ids), len(F)), np.complex64)
            for k, i in enumerate(ids):
                out[k, on] = make(i) * both[on]
            size = np.linalg.norm(out, axis=1, keepdims=True)
            return out / size, size[:, 0]
        ids = np.random.default_rng(seed).choice(n, min(training, n), replace=False)
        T, _ = batch(ids)
        val, vec = np.linalg.eigh(T.conj() @ T.T)
        order = np.argsort(val)[::-1]
        val, vec = val[order], vec[:, order]
        rank = int(np.searchsorted(np.cumsum(val) / val.sum(), 1 - tolerance)) + 1
        self.blocks = (T.T @ vec[:, :rank] / np.sqrt(val[:rank])).T              # building blocks, one per row
        self.mix, missing = np.zeros((n, rank), np.complex64), np.zeros(n)
        for a in range(0, n, 1000):
            h, size = batch(range(a, min(a + 1000, n)))
            c = h @ self.blocks.conj().T
            missing[a:a + 1000] = 1 - np.linalg.norm(c, axis=1) ** 2
            self.mix[a:a + 1000] = c * size[:, None]
        self.rank, self.lost, self.missing = rank, missing, float(missing.max())      # share of each wave the blocks cannot build
        df = 1 / SECONDS
        self.filters, self.size = [], np.zeros((len(rec.dets), n))
        for d in range(len(rec.dets)):
            b = self.blocks * np.divide(w[d], both, out=np.zeros_like(both), where=both > 0)
            self.filters.append(b.conj() * 4 * df)
            gram = 4 * df * (b @ b.conj().T)
            self.size[d] = np.einsum("jk,kl,jl->j", self.mix, gram, self.mix.conj(), optimize=True).real

    def slide(self, cut, d, times, ids=slice(None)):
        """Loudness squared of every wave at every time, in one detector."""
        z = (self.filters[d] * cut[d]) @ np.exp(2j * np.pi * F[:, None] * (MERGER_AT + times))
        m = self.mix[ids]
        out = np.empty((len(m), len(times)), np.float32)
        for a in range(0, len(m), 4000):
            y = m[a:a + 4000].conj() @ z
            out[a:a + 4000] = y.real ** 2 + y.imag ** 2
        return out / self.size[d][ids][:, None]

    def fit(self, cut, look=0.03, near=0.008, detectors=None):
        """ln likelihood of every wave: best arrival time, phase and loudness in each detector on its own."""
        some = np.linspace(0, len(self.q) - 1, 400).astype(int)
        wide, lnl = np.arange(-look, look, STEP), np.zeros(len(self.q))
        for d in range(len(self.rec.dets)):
            if detectors and self.rec.dets[d] not in detectors:
                continue
            t0 = wide[np.argmax(self.slide(cut, d, wide, some).max(0))]
            p = self.slide(cut, d, t0 + np.arange(-near, near, STEP))
            k = p.argmax(1).clip(1, p.shape[1] - 2)
            a, b, c = (p[np.arange(len(p)), k + j] for j in (-1, 0, 1))
            inside = (b >= a) & (b >= c) & (a + c < 2 * b)                       # then the peak lies between two samples
            lnl += np.where(inside, b + (a - c) ** 2 / np.where(inside, 8 * (2 * b - a - c), 1), np.maximum(a, c)) / 2
        return lnl

    def answer(self, lnl):
        """What the fit says about the spins. Farther pairs are more common than near ones, hence the size."""
        w = self.prior * self.size.sum(0) ** 1.5 * np.exp(lnl - lnl.max())
        w /= w.sum()
        o = np.argsort(self.chi)
        lo, mid, hi = np.interp([0.05, 0.5, 0.95], np.cumsum(w[o]), self.chi[o])
        back = self.chi < 0
        return {"loudness": float(np.sqrt(2 * lnl.max())), "chi_eff": [float(lo), float(mid), float(hi)], "backwards at all": float(w[back].sum()),
                "clearly backwards": float(w[self.chi < -0.1].sum()),
                "edge": float(lnl[back].max() - lnl[~back].max()),               # how much better the best backwards wave fits
                "best chi_eff": float(self.chi[lnl.argmax()]), "best q": float(self.q[lnl.argmax()]), "samples": float(1 / np.sum(w ** 2))}
