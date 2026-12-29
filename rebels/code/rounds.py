"""Find which binaries fit a recording by casting a net, round after round. Nothing that counts walks around here, so nothing gets lost.

Our first method (nautilus) follows its nose towards the best fits. The practice run showed that it cuts off part of the answer
when we rush it. This one works in four steps:
  1. A first round of binaries, spread over every chi_eff, so that big spins get tried even though LVK's assumptions find them rare.
  2. Scouts. A hundred binaries wander through all possibilities, first in a warm world where a bad fit hardly matters, then in an ever
     colder one, until they sit in every corner that fits.
  3. Lessons. Rounds that look harder where good fits have turned up. A part of each round always stays spread over everything.
  4. The learning stops, the net is frozen, and only throws made after that count. (A net that is shaped by its own catch weighs that
     catch too lightly. We fell into that trap first.) If the catch rests on a few lucky throws, it becomes one more lesson, and
     steps 2 to 4 start again, at most twice.
Every binary counts by how well it fits, divided by how hard we looked there. That makes the answer right on average, and the
scatter between the counts tells us how far off it can be.

This is the second version (28 December 2026, see FAINT_RULES.md). The first one had no scouts and trusted the quick sketch of the
chirp mass blindly, so it could miss a part of the answer for heavy, faint pairs. two_stories.py is the puzzle we built this one on.

Used by measure.py (--net ENOUGH).
"""
import lal
import lalsimulation as ls
import numpy as np
from cogwheel.utils import temporarily_change_attributes
from scipy.ndimage import gaussian_filter
from scipy.stats import t as student
from wave_wall import wave

POOL = 3_000_000                                     # binaries drawn from LVK's assumptions, to pick from
FIRST, A_LESSON, LESSONS, A_ROUND, NETS = 1200, 500, 2, 1000, 3      # tries in the first round and in a lesson; lessons for each net; tries in a round that counts; most nets
CHI, LNQ, VIEWS, TURNS = np.linspace(-1, 1, 81), 28, 12, 12     # boxes: steps of chi_eff, of ln(mass ratio), of the angle we see the pair from, of its wobble
LYING = np.array([0, 0.15, 0.3, 0.5, 0.7, 1.0])      # and of the heavier hole's spin in the plane of the orbit, which makes the pair wobble
FRIENDS, CLOSE = 600, 0.15                            # good fits we remember; which share of all good fits counts as the neighbourhood of a friend
WALKERS, A_WALK, LAST_WALK, WARM = 100, 8, 16, 0.15   # binaries that wander, steps at each temperature, steps at the last one; how warm it is at first
PARTS = np.array([0.25, 0.55, 0.2])                   # how many throws go to the boxes, close to a friend, and along the ridge of all friends
SLIDES = 25                                          # chirp masses in a quick sketch
F = np.arange(16.0, 1024.0, 0.5)
ANGLES = 2 * np.pi


def twin_mass(best, loud, noise, low, span, chi_eff, q):
    """For every mass ratio and chi_eff: the chirp mass (ln) that sounds most like the best fit, how sharp that is, and how alike the two are."""
    f = F[F >= low]
    times = np.exp(2j * np.pi * np.outer(np.arange(-0.04, 0.0401, 0.0005), f))

    def white(*p):
        h = wave(f, *p) / noise(f)
        return h / max(np.sqrt(np.sum(np.abs(h) ** 2)), 1e-30)          # the heaviest pairs are over before their notes reach LOW: silence
    ref = white(best["mchirp"], best["q"], best["chi"], best["chi"]).conj()
    grid = np.linspace(*np.log(span), 121)
    where, sharp, alike = (np.zeros((len(chi_eff), len(q))) for _ in range(3))
    for i, c in enumerate(chi_eff):
        for j, r in enumerate(q):
            rough = np.array([np.abs(times @ (white(np.exp(g), r, c, c) * ref)).max() for g in grid])
            k = int(rough.argmax())
            near = np.linspace(grid[max(k - 1, 0)], grid[min(k + 1, 120)], 15)
            fine = np.array([np.abs(times @ (white(np.exp(g), r, c, c) * ref)).max() for g in near])
            k = int(fine.argmax())
            where[i, j], alike[i, j] = near[k], fine[k]
            worse = np.r_[rough, fine] <= fine[k] * (1 - 1 / loud ** 2)          # the fit has dropped by 1 in ln likelihood
            sharp[i, j] = np.clip(np.where(worse, np.abs(np.r_[grid, near] - near[k]), 9).min(), 5e-4, 0.3)
    return where, sharp, alike


class Net:
    def __init__(self, post, noise, low, loud, rng, heaviest=np.inf):
        self.like, self.rng = post.likelihood, rng
        for p in post.prior.subpriors:
            if "mchirp" in getattr(p, "range_dic", {}):
                (lo, hi), self.least = p.range_dic["mchirp"], p.range_dic["lnq"][0]
        room = (hi / lo) ** 0.25                                       # cogwheel's range is made for loud signals. Faint ones need more room
        self.span = lo / room, min(hi * room, heaviest)                # chirp masses (suns, as seen on Earth)
        wide = self.draw_pool()
        # where to look first: everywhere, and a bit harder where a wave sounds like the best simple fit
        ref = self.like.par_dic_0
        best = {"mchirp": (ref["m1"] * ref["m2"]) ** 0.6 / (ref["m1"] + ref["m2"]) ** 0.2, "q": ref["m2"] / ref["m1"],
                "chi": float(np.clip((ref["m1"] * ref["s1z"] + ref["m2"] * ref["s2z"]) / (ref["m1"] + ref["m2"]), -0.95, 0.95))}
        self.cs, self.qs = np.linspace(-0.9, 0.9, 13), np.linspace(self.least, 0, 7)
        self.where, self.sharp, alike = twin_mass(best, loud, noise, low, self.span, self.cs, np.exp(self.qs))
        flat = len(LYING) - 1
        mid_c, mid_q = np.repeat((CHI[1:] + CHI[:-1]) / 2, LNQ * flat), np.tile(np.repeat(self.least * (1 - (np.arange(LNQ) + 0.5) / LNQ), flat), len(CHI) - 1)
        hint = wide * np.exp(-0.25 * loud ** 2 * (1 - self.table(alike, mid_c, mid_q).clip(0, 1) ** 2))
        self.wide = 0.5 * wide / wide.sum() + 0.5 * hint / hint.sum()
        # what the quick sketch needs: the main note of the recording, squeezed the way cogwheel does it
        self.f_ref, self.fbin = float(ref["f_ref"]), np.asarray(self.like.fbin, float)
        main = list(self.like.waveform_generator.m_arr).index(2)
        pair = [*zip(*self.like.waveform_generator.get_m_mprime_inds())].index((main, main))
        quiet = self.like.asd_drift[:, None] ** -2.0
        d = self.like._d_h_weights[main] * quiet.astype(np.float32)     # (time, detector, note)
        self.d_shape, self.d = d.shape[:2], d.reshape(-1, d.shape[2])
        self.hh = self.like._h_h_weights[pair].real * quiet
        self.start_over()

    def draw_pool(self):
        """A pool of binaries from LVK's assumptions, sorted into boxes. Returns how hard to look into each box if every chi_eff should get its turn."""
        g = np.linspace(self.least, 0, 4000)
        p = np.cosh(g / 2) ** 0.4                                      # every pair of masses equally likely
        self.lnq_curve, self.lnq_height = (np.cumsum(p) / p.sum(), g), 1 / np.trapezoid(p, g)
        lnq = np.interp(self.rng.random(POOL), *self.lnq_curve)
        a1, a2 = self.rng.random((2, POOL)) * 0.99
        c1, c2 = self.rng.uniform(-1, 1, (2, POOL))
        x = {k: v.astype(np.float32) for k, v in dict(lnq=lnq, a1=a1, a2=a2, c1=c1, c2=c2, chi=self.chi_eff(lnq, a1, c1, a2, c2)).items()}
        box = self.box({k: v.astype(float) for k, v in x.items()})
        order = np.argsort(box, kind="stable")
        self.pool = {k: v[order] for k, v in x.items()}
        self.start = np.searchsorted(box[order], np.arange((len(CHI) - 1) * LNQ * (len(LYING) - 1) + 1))
        self.share = np.diff(self.start) / POOL
        by_chi = self.share.reshape(-1, LNQ * (len(LYING) - 1)).sum(1).repeat(LNQ * (len(LYING) - 1))
        return self.share / np.maximum(by_chi, 1e-4) ** 0.7

    def start_over(self):
        self.rounds, self.rows, self.best_sketch, self.trail, self.scouted = [], [], -np.inf, None, 0

    # --- coordinates ---
    @staticmethod
    def chi_eff(lnq, a1, c1, a2, c2):
        q = np.exp(lnq)
        return (a1 * c1 + q * a2 * c2) / (1 + q)

    def box(self, x):
        i = np.clip(np.searchsorted(CHI, x["chi"]) - 1, 0, len(CHI) - 2) * LNQ + np.clip(((1 - x["lnq"] / self.least) * LNQ).astype(int), 0, LNQ - 1)
        return i * (len(LYING) - 1) + np.clip(np.searchsorted(LYING, x["a1"] * np.sqrt(np.maximum(1 - x["c1"] ** 2, 0))) - 1, 0, len(LYING) - 2)

    @staticmethod
    def view_step(x):
        return np.clip(((x["view"] + 1) / 2 * VIEWS).astype(int), 0, VIEWS - 1) * TURNS + (x["phase"] / ANGLES * TURNS).astype(int) % TURNS

    def table(self, z, c, lnq):
        """Read a table of twin_mass between its grid points."""
        i = np.clip((c - self.cs[0]) / (self.cs[1] - self.cs[0]), 0, len(self.cs) - 1.001)
        j = np.clip((lnq - self.qs[0]) / (self.qs[1] - self.qs[0]), 0, len(self.qs) - 1.001)
        a, b = np.asarray(i, int), np.asarray(j, int)
        u, v = i - a, j - b
        return z[a, b] * (1 - u) * (1 - v) + z[a + 1, b] * u * (1 - v) + z[a, b + 1] * (1 - u) * v + z[a + 1, b + 1] * u * v

    def cube(self, x):
        """Every property but the chirp mass, stretched so that LVK's assumptions fill a cube evenly."""
        return np.stack([np.interp(x["lnq"], *self.lnq_curve[::-1]), x["a1"] / 0.99, (x["c1"] + 1) / 2, x["a2"] / 0.99, (x["c2"] + 1) / 2,
                         (x["view"] + 1) / 2, x["phase"] / ANGLES, x["between"] / ANGLES], 1)

    @staticmethod
    def ridge(x, middle):
        """The same properties with chi_eff itself as a coordinate. Good fits line up here. MIDDLE keeps the two angles from wrapping around."""
        turn = lambda k, m: (x[k] / ANGLES - m + 0.5) % 1 - 0.5
        return np.stack([x["chi"], x["lnq"], x["a1"], x["a2"], x["c2"], x["view"], turn("phase", middle[0]), turn("between", middle[1])], 1)

    def uncube(self, u):
        """From the cube back to a binary."""
        x = dict(lnq=np.interp(u[:, 0], *self.lnq_curve), a1=0.99 * u[:, 1], c1=2 * u[:, 2] - 1, a2=0.99 * u[:, 3], c2=2 * u[:, 4] - 1,
                 view=2 * u[:, 5] - 1, phase=ANGLES * u[:, 6], between=ANGLES * u[:, 7])
        return {**x, "chi": self.chi_eff(*(x[name] for name in ("lnq", "a1", "c1", "a2", "c2")))}

    @staticmethod
    def fold(u):
        """Bounce off the walls of the cube; the two angles go around in circles."""
        u = u.copy()
        u[:, 6:8] %= 1
        u[:, :6] = 1 - np.abs(1 - np.abs(u[:, :6]) % 2)
        return u

    # --- throwing the net ---
    def throw(self, r, n):
        """N binaries for round R: from its boxes, close to friends (good fits of earlier rounds), and along the ridge of the friends."""
        rng = self.rng
        box = rng.choice(len(self.share), n, p=r["boxes"])
        i = self.start[box] + (rng.random(n) * (self.start[box + 1] - self.start[box])).astype(int)
        x = {k: v[i].astype(float) for k, v in self.pool.items()}
        seen = rng.choice(VIEWS * TURNS, n, p=r["views"])
        x["view"] = -1 + 2 * (seen // TURNS + rng.random(n)) / VIEWS     # cosine of the angle between total spin and line of sight
        x["phase"], x["between"] = ANGLES * (seen % TURNS + rng.random(n)) / TURNS, rng.uniform(0, ANGLES, n)      # where the pair is in its wobble; angle between the two spins
        x["out"], x["lnm"], x["part"] = np.zeros(n, bool), np.zeros(n), np.zeros(n, int)
        if "friends" not in r:
            return x
        x["part"] = part = rng.choice(3, n, p=PARTS)
        k = np.flatnonzero(part == 1)
        j = rng.integers(FRIENDS, size=len(k))
        u = self.fold(r["cube"][j] + rng.normal(size=(len(k), 8)) * r["step"][j])
        x["lnm"][k] = r["lnm"][j] + (self.apart(u, r["cube"][j]) * r["slope"][j]).sum(1) + r["rest"][j] * student.rvs(3, size=len(k), random_state=rng)
        for name, v in self.uncube(u).items():
            x[name][k] = v
        k = np.flatnonzero(part == 2)
        y = self.ridge(r["friends"], r["middle"])[rng.integers(FRIENDS, size=len(k))] + rng.normal(size=(len(k), 8)) @ r["lean"].T
        q, a1 = np.exp(y[:, 1]), np.where(np.abs(y[:, 2]) > 1e-6, y[:, 2], 1e-6)
        c1 = ((1 + q) * y[:, 0] - q * y[:, 3] * y[:, 4]) / a1
        x["out"][k] = ((y[:, 1] < self.least) | (y[:, 1] > 0) | (y[:, 2] < 0) | (y[:, 2] > 0.99) | (y[:, 3] < 0) | (y[:, 3] > 0.99) | (np.abs(c1) > 1)
                       | (np.abs(y[:, 4:6]) > 1).any(1) | (np.abs(y[:, 6:]) > 0.5).any(1))
        for name, v in dict(chi=y[:, 0], lnq=y[:, 1].clip(self.least, 0), a1=y[:, 2].clip(0, 0.99), c1=c1.clip(-1, 1), a2=y[:, 3].clip(0, 0.99), c2=y[:, 4].clip(-1, 1),
                            view=y[:, 5].clip(-1, 1), phase=(y[:, 6] + r["middle"][0]) % 1 * ANGLES, between=(y[:, 7] + r["middle"][1]) % 1 * ANGLES).items():
            x[name][k] = v
        return x

    @staticmethod
    def apart(u, c):
        """From C to U in the cube. The two angles go around in circles."""
        d = u - c
        d[..., 6:] = (d[..., 6:] + 0.5) % 1 - 0.5
        return d

    def looked_at(self, r, x):
        """How hard round R looked at binaries X with these chirp masses (ln), compared with LVK's assumptions about everything but the mass."""
        box, n = self.box(x), len(x["chi"])
        boxes = r["boxes"][box] / np.maximum(self.share[box], 1 / POOL) * r["views"][self.view_step(x)] * VIEWS * TURNS
        guess = self.expect(r, x["chi"], x["lnq"])
        mids, widths = self.masses(r, guess, np.where(np.isfinite(x["told"]), x["told"], guess), np.where(np.isfinite(x["s"]), x["s"], 0.1))
        mass = x["keep"] * (r["mass"]["ways"] @ (student.pdf((x["lnm"] - mids) / widths, 3) / widths))
        if "friends" not in r:
            return boxes * mass
        u, c, s, near = self.cube(x), r["cube"], r["step"], np.empty(n)
        for a in range(0, n, 250):
            d, total = self.apart(u[a:a + 250, None], c[None]), u[a:a + 250, None, :6] + c[None, :, :6]
            k = np.exp(-0.5 * (d / s) ** 2)
            k[..., :6] += np.exp(-0.5 * (total / s[:, :6]) ** 2) + np.exp(-0.5 * ((2 - total) / s[:, :6]) ** 2)
            k[..., 6:] += np.exp(-0.5 * ((np.abs(d[..., 6:]) - 1) / s[:, 6:]) ** 2)
            off = (x["lnm"][a:a + 250, None] - r["lnm"] - (d * r["slope"]).sum(2)) / r["rest"]
            near[a:a + 250] = ((k / (s * np.sqrt(2 * np.pi))).prod(2) * student.pdf(off, 3) / r["rest"]).mean(1)
        back, line = np.linalg.inv(r["lean"]), np.empty(n)
        z, c = self.ridge(x, r["middle"]) @ back.T, self.ridge(r["friends"], r["middle"]) @ back.T
        for a in range(0, n, 500):
            line[a:a + 500] = np.exp(-0.5 * ((z[a:a + 500, None] - c[None]) ** 2).sum(2)).mean(1)
        line *= np.abs(np.linalg.det(back)) / (2 * np.pi) ** 4
        # LVK's assumptions in the coordinates of the ridge
        usual = self.lnq_height * np.cosh(x["lnq"] / 2) ** 0.4 / 0.99 ** 2 / 4 * (1 + np.exp(x["lnq"])) / (2 * np.maximum(x["a1"], 1e-6))
        return (PARTS[0] * boxes + PARTS[2] * line / usual) * mass + PARTS[1] * near

    # --- listening ---
    def sketch(self, par, mchirp, q, reach):
        """Slide the chirp mass of one wave and see roughly how well its main note fits. Returns the best place (ln), its width and the fit."""
        with temporarily_change_attributes(self.like.waveform_generator, harmonic_modes=[(2, 2)]):
            h = self.like._get_linearfree_hplus_hcross_dt({**par, **self.like._ref_dic}, by_m=True)[0][0]              # (+ and x, note)
        u = np.linspace(max(-reach, np.log(self.span[0] / mchirp)), min(reach, np.log(self.span[1] / mchirp)), SLIDES)
        plain = np.array([wave(self.fbin, mchirp * np.exp(v), q, par["s1z"], par["s2z"]) for v in np.r_[0.0, u]])
        loud = np.abs(plain[0]) > 1e-3 * np.abs(plain[0]).max() * (self.fbin / self.fbin[0]) ** -3
        turn = np.divide(plain[1:], plain[0], out=np.ones_like(plain[1:]), where=loud)
        slid = h[:, None] * turn[None]                                                                                 # (+ and x, slide, note)
        dh = (self.d @ slid.reshape(-1, slid.shape[2]).conj().T.astype(np.complex64)).reshape(*self.d_shape, 2, SLIDES)
        # the best mix of + and x for each detector and moment (they differ a lot when the orbit wobbles)
        (pp, px), (_, xx) = np.einsum("db,psb,rsb->prds", self.hh, slid.conj(), slid)
        pp, xx = (z.real + 0.02 * (pp.real + xx.real) for z in (pp, xx))
        plus, cross = dh[:, :, 0], dh[:, :, 1]
        mix = xx * np.abs(plus) ** 2 + pp * np.abs(cross) ** 2 - 2 * (plus.conj() * px * cross).real
        fit = (0.5 * mix.max(0) / (pp * xx - np.abs(px) ** 2)).sum(0)
        v = np.exp(fit - fit.max())
        v /= v.sum()
        mid = v @ u
        return mid, float(np.sqrt(v @ (u - mid) ** 2 + (u[1] - u[0]) ** 2 / 6)), float(fit.max())

    def binary(self, x, i, mchirp):
        """The i-th binary of X with this chirp mass, in the words cogwheel uses."""
        q, away = np.exp(x["lnq"][i]), x["view"][i] < 0
        m1 = mchirp * (1 + q) ** 0.2 / q ** 0.6
        iota, s1x, s1y, s1z, s2x, s2y, s2z = ls.SimInspiralTransformPrecessingNewInitialConditions(
            np.arccos(x["view"][i]), (x["phase"][i] + np.pi * away) % ANGLES, np.arccos(x["c1"][i]), np.arccos(x["c2"][i]), x["between"][i],
            x["a1"][i], x["a2"][i], m1 * lal.MSUN_SI, m1 * q * lal.MSUN_SI, self.f_ref, 0.0)
        return dict(m1=m1, m2=m1 * q, s1z=s1z, s2z=s2z, s1x_n=s1x, s1y_n=s1y, s2x_n=s2x, s2y_n=s2y, iota=iota, f_ref=self.f_ref, l1=0.0, l2=0.0)

    def expect(self, r, chi, lnq):
        """The chirp mass (ln) we expect for such a binary: the table of twin_mass, moved to where the good fits are."""
        lo, hi = np.log(self.span)
        return np.clip(self.table(self.where, chi, lnq) + np.stack([np.ones(len(chi)), chi, lnq], 1) @ r["shift"], lo + 1e-3, hi - 1e-3)

    @staticmethod
    def masses(r, guess, told, s):
        """Three ways to choose a chirp mass (ln): what the sketch says, what we expect, and the masses of all good fits so far. Returns middles and widths."""
        m = r["mass"]
        return (np.stack([told + m["bias"], guess, np.full_like(guess, m["middle"])]),
                np.stack([np.hypot(1.3 * s, m["loose"]), np.full_like(guess, m["slack"]), np.full_like(guess, m["wide"])]))

    def listen(self, x, r):
        """How well each binary fits (ln likelihood), with a distance and a sky position that fit. Those that don't come from a friend get a chirp mass that suits them."""
        n, rng, (lo, hi) = len(x["chi"]), self.rng, np.log(self.span)
        lnl, extra = np.full(n, -np.inf), [None] * n
        x["told"], x["s"], x["fit"] = np.full((3, n), np.nan)
        x["keep"] = np.ones(n)
        guess = self.expect(r, x["chi"], x["lnq"])
        reach = np.clip(self.table(self.sharp, x["chi"], x["lnq"]) * r["reach"], 0.004, 1.0)
        for i in np.flatnonzero(~x["out"]):
            try:
                mid, s, fit = self.sketch(self.binary(x, i, np.exp(guess[i])), np.exp(guess[i]), np.exp(x["lnq"][i]), reach[i])
            except RuntimeError:                                       # LVK's recipe cannot follow a few extreme binaries
                continue
            if not np.isfinite(fit):                                   # a pair so heavy that it is silent in our notes. The sketch has nothing to say then
                mid, s, fit = 0.0, 0.3, 0.0
            x["told"][i], x["s"][i], x["fit"][i] = guess[i] + mid, s, fit
            self.best_sketch = max(self.best_sketch, fit)
            x["keep"][i] = np.clip(np.exp(fit - self.best_sketch + r["patience"]), 0.2, 1)
            if x["part"][i] != 1:
                if rng.random() > x["keep"][i]:                        # hopeless ones get a full listen only now and then, and then count more
                    continue
                mids, widths = self.masses(r, guess[i:i + 1], x["told"][i:i + 1], x["s"][i:i + 1])
                k = rng.choice(3, p=r["mass"]["ways"])
                x["lnm"][i] = mids[k, 0] + widths[k, 0] * student.rvs(3, random_state=rng)
            if lo < x["lnm"][i] < hi:
                par = self.binary(x, i, np.exp(x["lnm"][i]))
                lnl[i], info = self.like.lnlike_and_metadata(par)
                if lnl[i] > self.like._max_lnl_marginalized - 17:
                    extra[i] = {**par, **self.like.get_blob(info)}
        return lnl, extra

    def weigh(self, x, looked):
        """How well each binary fits, divided by how hard we looked there. Returns the ln weights and the ln evidence. The evidence counts as if
        every chirp mass from 5 to 200 suns had been possible, whatever range we tried, so that two runs can be compared."""
        norm = (200 ** 2 - 5 ** 2) / 2
        lnw = np.full(len(looked), -np.inf)
        ok = np.isfinite(x["lnl"])
        lnw[ok] = x["lnl"][ok] + 2 * x["lnm"][ok] - np.log(norm) - np.log(looked[ok])      # LVK's assumptions: chirp masses grow in number with their size
        return lnw, float(lnw.max() + np.log(np.mean(np.exp(lnw - lnw.max()))))

    # --- learning ---
    def good_fits(self):
        """Everything heard so far, and how much each binary counts. With few good fits, the next best ones speak too."""
        x = {k: np.concatenate([r[k] for r in self.rows]) for k in self.rows[0]}
        lnw, self.evidence = self.weigh(x, x["all"] / len(x["all"]))
        lnw, soft = lnw - lnw.max(), 1.0
        v = np.exp(lnw)
        while v.sum() ** 2 / (v ** 2).sum() < 100 and soft > 0.05:
            soft *= 0.8
            v = np.exp(soft * lnw)
        return x, v / v.sum(), np.exp(0.5 * soft * lnw)

    def scout(self, say):
        """The scouts. WALKERS binaries wander around, first in a warm world where a bad fit hardly matters, so that they get everywhere. Then it cools down
        step by step, and those who sit near a good place move there and multiply. That finds the small corners which the lessons miss. Each step copies the
        difference between two others, in some or all of its properties (differential evolution).
        This only teaches us where to look. What counts are the throws that come after it."""
        rng, (lo, hi), n = self.rng, np.log(self.span), WALKERS
        x = {k: np.concatenate([r[k] for r in self.rows]) for k in ("lnq", "a1", "c1", "a2", "c2", "view", "phase", "between", "lnm", "lnl", "all")}
        flat, l = self.weigh(x, x["all"] / len(x["all"]))[0] - np.where(np.isfinite(x["lnl"]), x["lnl"], 0), x["lnl"]

        def worth(lnw):
            w = np.exp(lnw - lnw.max())
            return w.sum() ** 2 / (w ** 2).sum()

        def warmest(lnw, l, start, enough):                             # how cold can it get before fewer than ENOUGH of them count?
            a, b = start, 1.0
            if worth(lnw + (b - start) * l) >= enough:
                return 1.0
            for _ in range(30):
                a, b = ((a + b) / 2, b) if worth(lnw + ((a + b) / 2 - start) * l) >= enough else (a, (a + b) / 2)
            return a
        cold = max(warmest(flat, l, 0.0, n), WARM)
        w = np.exp(flat + cold * l - (flat + cold * l).max())
        pick = np.searchsorted(np.cumsum(w), (np.arange(n) + rng.random()) / n * w.sum()).clip(0, len(w) - 1)
        u, l = np.c_[self.cube(x)[pick], x["lnm"][pick]], l[pick]
        while True:
            trail, moved, steps = [], 0, LAST_WALK if cold == 1 else A_WALK
            for _ in range(steps):
                for i in range(n):
                    a, b = rng.choice(n, 2, replace=False)
                    some = rng.random(9) < rng.choice([0.3, 0.6, 1.0])
                    if not some.any():
                        some[rng.integers(9)] = True
                    d = u[a] - u[b]
                    d[6:8] = (d[6:8] + 0.5) % 1 - 0.5
                    step = 1.0 if rng.random() < 0.1 else 2.38 / np.sqrt(2 * some.sum()) * rng.uniform(0.4, 1.2)
                    new = u[i] + some * (step * d + rng.normal(size=9) * np.r_[np.full(8, 0.01), 0.002])
                    new[:8] = self.fold(new[None, :8])
                    if not lo < new[8] < hi:
                        continue
                    try:
                        fit = self.like.lnlike_and_metadata(self.binary(self.uncube(new[None]), 0, np.exp(new[8])))[0]
                    except RuntimeError:
                        continue
                    if np.log(rng.random()) < cold * (fit - l[i]) + 2 * (new[8] - u[i, 8]):      # LVK's assumptions fill the cube evenly, and heavier pairs are more common
                        u[i], l[i] = new, fit
                        moved += 1
                trail.append((u.copy(), l.copy()))
            self.scouted += steps * n
            say(f"scouts: coldness {cold:.2f}, average fit {l.mean():.1f}, best {l.max():.1f}, moved {moved / steps / n:.2f} of the time")
            if cold == 1:
                break
            colder = max(warmest(np.zeros(n), l, cold, 0.5 * n), min(1.1 * cold, 1.0))
            w = np.exp((colder - cold) * (l - l.max()))
            pick = np.searchsorted(np.cumsum(w), (np.arange(n) + rng.random()) / n * w.sum()).clip(0, n - 1)
            u, l, cold = u[pick].copy(), l[pick].copy(), 1.0 if colder > 0.93 else colder
        u2, l2 = np.concatenate([s[0] for s in trail]), np.concatenate([s[1] for s in trail])
        self.trail = {**self.uncube(u2), "lnm": u2[:, 8], "lnl": l2}
        say(f"scouts: below zero {np.mean(self.trail['chi'] < 0):.3f}, below -0.1 {np.mean(self.trail['chi'] < -0.1):.3f}")

    def next_round(self):
        """Where to look next, given everything heard so far."""
        if not self.rounds:
            return {"boxes": self.wide, "views": np.full(VIEWS * TURNS, 1 / (VIEWS * TURNS)), "shift": np.zeros(3), "reach": 12.0,
                    "patience": np.inf, "mass": {"bias": 0.0, "loose": 0.0, "slack": 0.3, "middle": np.log(self.span).mean(), "wide": 0.3, "ways": np.array([0.5, 0.5, 0.0])}}
        x, v, half = self.good_fits()
        half /= half.sum()
        # how far can we trust the sketch? For light pairs it finds the chirp mass to a hair, for heavy ones it is hardly better than a guess
        spread = lambda z, w: (w @ z, max(np.sqrt(w @ (z - w @ z) ** 2), 1e-4))
        told = np.isfinite(x["told"])
        known, z = v[told] / v[told].sum(), {name: x[name][told] for name in ("lnm", "told", "s", "fit", "chi", "lnq")}
        mass = dict(zip(("bias", "loose"), spread(z["lnm"] - z["told"], known)))
        worse = np.sort(self.best_sketch - z["fit"]), known[np.argsort(self.best_sketch - z["fit"])]
        patience = max(10.0, 4 + worse[0][np.searchsorted(np.cumsum(worse[1]), 0.99).clip(0, len(known) - 1)])
        if self.trail:                                                  # half of what we know comes from the lessons (less if they fit much worse), half from those who wandered
            n, sure = len(self.trail["chi"]), v > 0
            say = 0.5 * np.exp(min(0.0, v[sure] @ x["lnl"][sure] - self.trail["lnl"].mean() + 1))
            x = {k: np.concatenate([x[k], self.trail[k]]) for k in self.trail}
            v, half = (np.concatenate([say * z, np.full(n, (1 - say) / n)]) for z in (v, half))
        # chirp mass: how far the good fits sit from the table of twin_mass
        off, sharp = x["lnm"] - self.table(self.where, x["chi"], x["lnq"]), self.table(self.sharp, x["chi"], x["lnq"])
        A, k = np.stack([np.ones(len(v)), x["chi"], x["lnq"]], 1), v / sharp ** 2
        r = {"patience": patience, "mass": mass, "shift": np.linalg.solve((A * k[:, None]).T @ A + np.diag([1e-6, 1, 1]) * k.sum() * 0.02, (A * k[:, None]).T @ off)}
        r["reach"] = float(np.clip(4 + 4 * np.sqrt(np.sum(v * ((off - A @ r["shift"]) / sharp) ** 2)), 6, 20))
        mass["slack"], (mass["middle"], mass["wide"]) = max(np.sqrt(v @ (off - A @ r["shift"]) ** 2), 1e-3), spread(x["lnm"], v)
        mass["ways"] = self.rounds[-1]["mass"]["ways"] if self.rounds[-1]["mass"]["ways"].min() > 0 else np.full(3, 1 / 3)
        mids, widths = self.masses(r, self.expect(r, z["chi"], z["lnq"]), z["told"], z["s"])
        caught = mass["ways"][:, None] * student.pdf((z["lnm"] - mids) / widths, 3) / widths
        mass["ways"] = (0.5 * mass["ways"] + 0.5 * (caught / caught.sum(0)) @ known).clip(0.15, None)
        mass["ways"] /= mass["ways"].sum()
        # boxes: a quarter everywhere, half close to the good fits, a quarter around them
        blur = lambda c, s: gaussian_filter(np.bincount(self.box(x), c, len(self.share)).reshape(-1, LNQ, len(LYING) - 1), (s, s, s / 2)).ravel() * (self.share > 0)
        near, far = blur(v, 1.0), blur(half, 2.5)
        views = gaussian_filter(np.bincount(self.view_step(x), v, VIEWS * TURNS).reshape(VIEWS, TURNS), 1.0, mode=("nearest", "wrap")).ravel()
        boxes = 0.25 * self.wide + 0.5 * near / near.sum() + 0.25 * far / far.sum()
        r["boxes"], r["views"] = boxes / boxes.sum(), 0.3 / len(views) + 0.7 * views / views.sum()
        # friends: good fits. How far we step away from each of them, and how the chirp mass goes along, we learn from its neighbours
        pick = np.searchsorted(np.cumsum(v), (np.arange(FRIENDS) + self.rng.random()) / FRIENDS).clip(0, len(v) - 1)
        r["friends"] = {k: x[k][pick] for k in ("chi", "lnq", "a1", "c1", "a2", "c2", "view", "phase", "between")}
        u, sure = self.cube(x), np.flatnonzero(v > 1e-6 * v.max())
        middle = np.angle(v @ np.exp(2j * np.pi * u[:, 6:])) / ANGLES
        size = np.sqrt(v @ self.apart(u, np.r_[v @ u[:, :6], middle]) ** 2).clip(0.04, None)
        r["cube"], r["lnm"], r["rest"] = u[pick], np.empty(FRIENDS), np.empty(FRIENDS)
        r["step"], r["slope"] = np.empty((2, FRIENDS, 8))
        for i in np.unique(pick):
            d, me = self.apart(u[sure], u[i]), pick == i
            near = np.argsort(((d / size) ** 2).sum(1))
            near = near[:max(np.searchsorted(np.cumsum(v[sure][near]), CLOSE) + 1, 40)]
            w, d, m = v[sure][near] / v[sure][near].sum(), d[near], x["lnm"][sure][near]
            s = np.sqrt(w @ (d - w @ d) ** 2).clip(0.015, None)
            X, y = (d - w @ d) / s, m - w @ m
            b = np.linalg.solve((X * w[:, None]).T @ X + (0.05 + 8 * (w ** 2).sum()) * np.eye(8), (X * w[:, None]).T @ y)
            r["step"][me], r["slope"][me], r["lnm"][me] = 0.8 * s, b / s, w @ m - (w @ d) @ (b / s)
            r["rest"][me] = np.clip(1.2 * np.sqrt(w @ (y - X @ b) ** 2), 5e-4, 0.4)
        # the ridge: good fits line up along chi_eff
        r["middle"] = middle
        y = self.ridge(x, middle)
        y = y - v @ y
        r["lean"] = 0.8 * np.linalg.cholesky((y * v[:, None]).T @ y + np.diag(np.array([0.01, 0.04, 0.03, 0.03, 0.06, 0.06, 0.03, 0.03]) ** 2))
        return r

    def round(self, r, n):
        """Throw N binaries the way round R says. LOOKED: how hard this round looked at each of them."""
        x = self.throw(r, n)
        x["lnl"], extra = self.listen(x, r)
        x["looked"] = self.looked_at(r, x)
        return x, extra

    def remember(self, r, x):
        """Add the throws X of round R to what we learn from. There, every throw is weighed by where all rounds together looked (ALL)."""
        n, same = len(x["chi"]), self.rounds and self.rounds[-1] is r
        x["all"] = n * x["looked"]
        for old, many in {id(old): (old, sum(len(y["chi"]) for y, z in zip(self.rows, self.rounds) if z is old)) for old in self.rounds}.values():
            x["all"] += many * (x["looked"] if old is r else self.looked_at(old, x))
        if not same:
            for y in self.rows:
                y["by last"] = self.looked_at(r, y)
        for y in self.rows:
            y["all"] += n * y["by last"]
        x["by last"] = x["looked"]
        self.rounds.append(r)
        self.rows.append(x)

    def run(self, enough, most=30000, say=lambda text: None):
        """Learn where to look, freeze the net, and throw it until the catch is worth ENOUGH independent samples (or MOST tries are used up).
        A net that catches badly only teaches: it makes way for a better one, at most twice. Only the last net counts."""
        worth = lambda w: w.sum() ** 2 / (w ** 2).sum()
        for net in range(1, NETS + 1):
            if net == 1:
                r = self.next_round()
                self.remember(r, self.round(r, FIRST)[0])
            self.scout(say)
            for _ in range(LESSONS):
                r = self.next_round()
                self.remember(r, self.round(r, A_LESSON)[0])
            r, catch, extra, before = self.next_round(), [], [], sum(len(y["chi"]) for y in self.rows) + self.scouted
            say(f"net {net}: learned from {before} tries, evidence {self.evidence:.2f}, masses {r['mass']['ways'].round(2)}, patience {r['patience']:.0f}")
            while True:
                x, e = self.round(r, A_ROUND)
                catch.append(x)
                extra += e
                x = {k: np.concatenate([y[k] for y in catch]) for k in catch[0]}
                lnw, evidence = self.weigh(x, x["looked"])
                w = np.exp(lnw - lnw.max())
                n, share = len(w), w.max() / w.sum()
                say(f"net {net}: {n} count, worth {worth(w):.0f}, biggest single share {share:.3f}, below zero {w[x['chi'] < 0].sum() / w.sum():.3f}, evidence {evidence:.2f}")
                over, poor = before + n >= most, n >= 2 * A_ROUND and (worth(w) < 0.02 * n or share > 0.1)
                if over or poor and net < NETS or n >= 2 * A_ROUND and worth(w) >= enough:
                    break
            if over or not poor:
                break
            self.remember(r, x)
        keep = np.array([e is not None for e in extra]) & (w > 1e-7 * w.max())
        return x, w, keep, [extra[i] for i in np.flatnonzero(keep)], evidence, before + n
