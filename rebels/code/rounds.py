"""Find which binaries fit a recording by trying thousands of them in rounds. Nothing walks around here, so nothing gets lost.

Our first method (nautilus) follows its nose towards the best fits. The practice run showed that it cuts off part of the answer
when we rush it. This one casts a net instead:
  - every binary is drawn from LVK's starting assumptions or close to a good fit of an earlier round;
  - the first round is spread over every chi_eff, so big spins get tried even though LVK's assumptions find them rare;
  - each next round looks harder where good fits turned up, but a part of it always stays spread over everything;
  - then the learning stops, the net is frozen, and only throws made after that count. (A net that is shaped by its own catch
    weighs that catch too lightly. We fell into that trap first.)
Every binary counts by how well it fits, divided by how hard we looked there. That makes the answer right on average, and the
scatter between the counts tells us how far off it can be.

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
FIRST, A_LESSON, LESSONS, A_ROUND = 1200, 500, 12, 1000        # tries in the first round and in a lesson; most lessons; tries in a round that counts
CHI, LNQ, VIEWS = np.linspace(-1, 1, 81), 28, 12     # boxes: steps of chi_eff, of ln(mass ratio), and of the angle we see the pair from
FRIENDS = 400                                        # good fits we remember
SLIDES, PATIENCE = 25, 14.0                          # chirp masses in a quick sketch; how much worse (ln likelihood) a sketch may fit before we skip
F = np.arange(16.0, 1024.0, 0.5)
ANGLES = 2 * np.pi


def twin_mass(best, loud, noise, low, span, chi_eff, q):
    """For every mass ratio and chi_eff: the chirp mass (ln) that sounds most like the best fit, how sharp that is, and how alike the two are."""
    f = F[F >= low]
    times = np.exp(2j * np.pi * np.outer(np.arange(-0.04, 0.0401, 0.0005), f))

    def white(*p):
        h = wave(f, *p) / noise(f)
        return h / np.sqrt(np.sum(np.abs(h) ** 2))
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
        self.span = lo, min(hi, heaviest)                              # chirp masses (suns, as seen on Earth)
        # a pool of binaries from LVK's assumptions, sorted into boxes
        g = np.linspace(self.least, 0, 4000)
        p = np.cosh(g / 2) ** 0.4                                      # every pair of masses equally likely
        self.lnq_curve, self.lnq_height = (np.cumsum(p) / p.sum(), g), 1 / np.trapezoid(p, g)
        lnq = np.interp(rng.random(POOL), *self.lnq_curve)
        a1, a2 = rng.random((2, POOL)) * 0.99
        c1, c2 = rng.uniform(-1, 1, (2, POOL))
        x = dict(lnq=lnq, a1=a1, a2=a2, c1=c1, c2=c2, chi=self.chi_eff(lnq, a1, c1, a2, c2))
        box = self.box(x)
        order = np.argsort(box, kind="stable")
        self.pool = {k: v[order].astype(np.float32) for k, v in x.items()}
        self.start = np.searchsorted(box[order], np.arange((len(CHI) - 1) * LNQ + 1))
        self.share = np.diff(self.start) / POOL
        # where to look first: everywhere, and a bit harder where a wave sounds like the best simple fit
        ref = self.like.par_dic_0
        best = {"mchirp": (ref["m1"] * ref["m2"]) ** 0.6 / (ref["m1"] + ref["m2"]) ** 0.2, "q": ref["m2"] / ref["m1"],
                "chi": float(np.clip((ref["m1"] * ref["s1z"] + ref["m2"] * ref["s2z"]) / (ref["m1"] + ref["m2"]), -0.95, 0.95))}
        self.cs, self.qs = np.linspace(-0.9, 0.9, 13), np.linspace(self.least, 0, 7)
        self.where, self.sharp, alike = twin_mass(best, loud, noise, low, self.span, self.cs, np.exp(self.qs))
        mid_c, mid_q = np.repeat((CHI[1:] + CHI[:-1]) / 2, LNQ), np.tile(self.least * (1 - (np.arange(LNQ) + 0.5) / LNQ), len(CHI) - 1)
        by_chi = np.repeat(self.share.reshape(-1, LNQ).sum(1), LNQ)
        wide = self.share / np.maximum(by_chi, 1e-4) ** 0.7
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
        self.rounds, self.rows, self.best_sketch = [], [], -np.inf

    # --- coordinates ---
    @staticmethod
    def chi_eff(lnq, a1, c1, a2, c2):
        q = np.exp(lnq)
        return (a1 * c1 + q * a2 * c2) / (1 + q)

    def box(self, x):
        return np.clip(np.searchsorted(CHI, x["chi"]) - 1, 0, len(CHI) - 2) * LNQ + np.clip(((1 - x["lnq"] / self.least) * LNQ).astype(int), 0, LNQ - 1)

    @staticmethod
    def view_step(x):
        return np.clip(((x["view"] + 1) / 2 * VIEWS).astype(int), 0, VIEWS - 1)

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

    # --- throwing the net ---
    def throw(self, r, n):
        """N binaries for round R: from its boxes, close to friends (good fits of earlier rounds), and along the ridge of the friends."""
        rng = self.rng
        box = rng.choice(len(self.share), n, p=r["boxes"])
        i = self.start[box] + (rng.random(n) * (self.start[box + 1] - self.start[box])).astype(int)
        x = {k: v[i].astype(float) for k, v in self.pool.items()}
        x["view"] = -1 + 2 * (rng.choice(VIEWS, n, p=r["views"]) + rng.random(n)) / VIEWS      # cosine of the angle between total spin and line of sight
        x["phase"], x["between"] = rng.uniform(0, ANGLES, (2, n))       # where the pair is in its wobble; angle between the two spins
        x["out"] = np.zeros(n, bool)
        if len(r["parts"]) == 1:
            return x
        part = rng.choice(3, n, p=r["parts"])
        k = np.flatnonzero(part == 1)
        u = self.cube(r["friends"])[rng.integers(FRIENDS, size=len(k))] + rng.normal(size=(len(k), 8)) * r["step"]
        u[:, 6:] %= 1
        u[:, :6] = 1 - np.abs(1 - np.abs(u[:, :6]) % 2)                 # bounce off the walls
        for name, v in dict(lnq=np.interp(u[:, 0], *self.lnq_curve), a1=0.99 * u[:, 1], c1=2 * u[:, 2] - 1, a2=0.99 * u[:, 3], c2=2 * u[:, 4] - 1,
                            view=2 * u[:, 5] - 1, phase=ANGLES * u[:, 6], between=ANGLES * u[:, 7]).items():
            x[name][k] = v
        x["chi"][k] = self.chi_eff(*(x[name][k] for name in ("lnq", "a1", "c1", "a2", "c2")))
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

    def looked_at(self, r, x):
        """How hard each part of round R looked at binaries X, compared with LVK's assumptions. Shape (parts, binaries)."""
        box = self.box(x)
        boxes = r["boxes"][box] / np.maximum(self.share[box], 1 / POOL) * r["views"][self.view_step(x)] * VIEWS
        if len(r["parts"]) == 1:
            return boxes[None]
        n, friends = len(boxes), r["friends"]
        u, c, s, near = self.cube(x), self.cube(friends), r["step"], np.empty(n)
        for a in range(0, n, 500):
            d, total = u[a:a + 500, None] - c[None], u[a:a + 500, None] + c[None]
            k = np.exp(-0.5 * (d / s) ** 2)
            k[..., :6] += np.exp(-0.5 * (total[..., :6] / s[:6]) ** 2) + np.exp(-0.5 * ((2 - total[..., :6]) / s[:6]) ** 2)
            k[..., 6:] += np.exp(-0.5 * ((d[..., 6:] - 1) / s[6:]) ** 2) + np.exp(-0.5 * ((d[..., 6:] + 1) / s[6:]) ** 2)
            near[a:a + 500] = (k / (s * np.sqrt(2 * np.pi))).prod(2).mean(1)
        back = np.linalg.inv(r["lean"])
        z, c, line = self.ridge(x, r["middle"]) @ back.T, self.ridge(friends, r["middle"]) @ back.T, np.empty(n)
        for a in range(0, n, 2000):
            line[a:a + 2000] = np.exp(-0.5 * ((z[a:a + 2000, None] - c[None]) ** 2).sum(2)).mean(1)
        line *= np.abs(np.linalg.det(back)) / (2 * np.pi) ** 4
        # LVK's assumptions in the coordinates of the ridge
        usual = self.lnq_height * np.cosh(x["lnq"] / 2) ** 0.4 / 0.99 ** 2 / 4 * (1 + np.exp(x["lnq"])) / (2 * np.maximum(x["a1"], 1e-6))
        return np.stack([boxes, near, line / usual])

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

    def listen(self, x, r):
        """How well each binary fits (ln likelihood) at a chirp mass that suits it, with a distance and a sky position that fit."""
        n, rng = len(x["chi"]), self.rng
        lnl, lnm, looked, extra = np.full(n, -np.inf), np.zeros(n), np.ones(n), [None] * n
        lo, hi = np.log(self.span)
        guess = np.clip(self.table(self.where, x["chi"], x["lnq"]) + np.stack([np.ones(n), x["chi"], x["lnq"]], 1) @ r["shift"], lo + 1e-3, hi - 1e-3)
        reach = np.clip(self.table(self.sharp, x["chi"], x["lnq"]) * r["reach"], 0.004, 1.0)
        for i in np.flatnonzero(~x["out"]):
            try:
                mid, s, fit = self.sketch(self.binary(x, i, np.exp(guess[i])), np.exp(guess[i]), np.exp(x["lnq"][i]), reach[i])
            except RuntimeError:                                       # LVK's recipe cannot follow a few extreme binaries
                continue
            self.best_sketch = max(self.best_sketch, fit)
            keep = np.clip(np.exp(fit - self.best_sketch + PATIENCE), 0.2, 1)
            if rng.random() > keep:                                    # hopeless ones get a full listen only now and then, and then count more
                continue
            s *= 1.3
            u = student.rvs(3, random_state=rng)
            lnm[i], looked[i] = guess[i] + mid + s * u, keep * student.pdf(u, 3) / s
            if lo < lnm[i] < hi:
                par = self.binary(x, i, np.exp(lnm[i]))
                lnl[i], info = self.like.lnlike_and_metadata(par)
                if lnl[i] > self.like._max_lnl_marginalized - 17:
                    extra[i] = {**par, **self.like.get_blob(info)}
        return lnl, lnm, looked, extra

    def weigh(self, x, looked):
        """How well each binary fits, divided by how hard we looked there. Returns the ln weights and the ln evidence."""
        norm = (self.span[1] ** 2 - self.span[0] ** 2) / 2
        lnw = x["lnl"] + 2 * x["lnm"] - np.log(norm) - np.log(looked)   # LVK's assumptions: chirp masses grow in number with their size
        return lnw, float(lnw.max() + np.log(np.mean(np.exp(lnw - lnw.max()))))

    # --- learning ---
    def next_round(self):
        """Where to look next, given everything heard so far."""
        if not self.rounds:
            return {"boxes": self.wide, "views": np.full(VIEWS, 1 / VIEWS), "shift": np.zeros(3), "reach": 12.0, "parts": np.ones(1)}
        x = {k: np.concatenate([r[k] for r in self.rows]) for k in self.rows[0]}
        lnw, soft = x["lnw"] - x["lnw"].max(), 1.0
        v = np.exp(lnw)
        while v.sum() ** 2 / (v ** 2).sum() < 100 and soft > 0.05:       # few good fits so far: let the next best ones speak too
            soft *= 0.8
            v = np.exp(soft * lnw)
        v, half = v / v.sum(), np.exp(0.5 * soft * lnw)
        half /= half.sum()
        # chirp mass: how far the good fits sit from the table of twin_mass
        off, sharp = x["lnm"] - self.table(self.where, x["chi"], x["lnq"]), self.table(self.sharp, x["chi"], x["lnq"])
        A, k = np.stack([np.ones(len(v)), x["chi"], x["lnq"]], 1), v / sharp ** 2
        shift = np.linalg.solve((A * k[:, None]).T @ A + np.diag([1e-6, 1, 1]) * k.sum() * 0.02, (A * k[:, None]).T @ off)
        reach = float(np.clip(4 + 4 * np.sqrt(np.sum(v * ((off - A @ shift) / sharp) ** 2)), 6, 20))
        # boxes: a quarter everywhere, half close to the good fits, a quarter around them
        blur = lambda c, s: gaussian_filter(np.bincount(self.box(x), c, len(self.share)).reshape(-1, LNQ), s).ravel() * (self.share > 0)
        near, far = blur(v, 1.0), blur(half, 2.5)
        boxes = 0.25 * self.wide + 0.5 * near / near.sum() + 0.25 * far / far.sum()
        r = {"boxes": boxes / boxes.sum(), "views": 0.3 / VIEWS + 0.7 * np.bincount(self.view_step(x), v, VIEWS), "shift": shift, "reach": reach}
        # friends: good fits, and the size and direction of the steps we take away from them
        pick = np.searchsorted(np.cumsum(v), (np.arange(FRIENDS) + self.rng.random()) / FRIENDS).clip(0, len(v) - 1)
        r["friends"] = {k: x[k][pick] for k in ("chi", "lnq", "a1", "c1", "a2", "c2", "view", "phase", "between")}
        u = self.cube(x)
        r["step"] = 0.5 * np.sqrt(v @ (u - v @ u) ** 2).clip(0.04, 0.6)
        r["middle"] = np.angle(v @ np.exp(2j * np.pi * u[:, 6:])) / ANGLES
        y = self.ridge(x, r["middle"])
        y = y - v @ y
        r["lean"] = 0.65 * np.linalg.cholesky((y * v[:, None]).T @ y + np.diag(np.array([0.01, 0.04, 0.03, 0.03, 0.06, 0.06, 0.03, 0.03]) ** 2))
        # which of the three ways of throwing would have caught the good fits?
        last = self.rounds[-1]["parts"]
        parts = last if len(last) == 3 else np.full(3, 1 / 3)
        some = np.flatnonzero(v > 1e-4 * v.max())
        caught = parts[:, None] * self.looked_at({**r, "parts": parts}, {k: a[some] for k, a in x.items()})
        parts = 0.5 * parts + 0.5 * (caught / caught.sum(0)) @ v[some] / v[some].sum()
        r["parts"] = parts.clip(0.15, None) / parts.clip(0.15, None).sum()
        return r

    def round(self, r, n):
        """Throw N binaries the way round R says. For learning they are weighed by where all rounds up to this one looked."""
        x = self.throw(r, n)
        x["lnl"], x["lnm"], near, extra = self.listen(x, r)
        self.rounds.append(r)
        many = np.array([len(y["chi"]) for y in self.rows] + [n])
        x["looked"] = r["parts"] @ self.looked_at(r, x) * near          # by this round alone
        x["lnw"], _ = self.weigh(x, (many / many.sum()) @ np.array([b["parts"] @ self.looked_at(b, x) for b in self.rounds]) * near)
        self.rows.append(x)
        return x, extra

    def run(self, enough, most=30000, say=lambda text: None):
        """Learn where to look, freeze the net, and throw it until the catch is worth ENOUGH independent samples (or MOST tries are used up).
        A net that catches badly makes way for a better one, at most twice. Every frozen net counts, each by what its catch is worth."""
        worth = lambda w: w.sum() ** 2 / (w ** 2).sum()
        nets, done = [], False
        while not done:
            for k in range(LESSONS // 3 if nets else LESSONS):         # a second or third net builds on the first
                x, _ = self.round(self.next_round(), A_LESSON if self.rounds else FIRST)
                w = np.exp(x["lnw"] - x["lnw"].max())
                say(f"learning: {sum(len(y['chi']) for y in self.rows)} tried, this round worth {worth(w):.0f}, parts {self.rounds[-1]['parts'].round(2)}")
                if k >= 3 and worth(w) > 0.08 * len(w):
                    break
            r, catch, extra, poor = self.next_round(), [], [], False
            while not (done or poor):
                x, e = self.round(r, A_ROUND)
                catch.append(x)
                extra += e
                x = {k: np.concatenate([y[k] for y in catch]) for k in catch[0]}
                lnw, evidence = self.weigh(x, x["looked"])
                w = np.exp(lnw - lnw.max())
                n, tried = len(w), sum(len(y["chi"]) for y in self.rows)
                total = worth(w) + sum(worth(b[1]) for b in nets)
                say(f"net {len(nets) + 1}: {n} count, worth {worth(w):.0f} (all nets {total:.0f}), biggest single share {w.max() / w.sum():.3f}, "
                    f"below zero {w[x['chi'] < 0].sum() / w.sum():.3f}, evidence {evidence:.2f}, should be 1: {np.mean(~x['out'] / (r['parts'] @ self.looked_at(r, x))):.2f}")
                done = total >= enough or tried >= most
                poor = len(nets) < 2 and n >= 3000 and worth(w) < 0.03 * n
            nets.append((x, w / w.sum(), extra, evidence))
        trust = np.array([worth(b[1]) for b in nets])
        trust /= trust.sum()
        x = {k: np.concatenate([b[0][k] for b in nets]) for k in nets[0][0]}
        w, extra = np.concatenate([t * b[1] for t, b in zip(trust, nets)]), sum((b[2] for b in nets), [])
        evidence += float(np.log(trust @ np.exp([b[3] - evidence for b in nets])))
        keep = np.array([e is not None for e in extra]) & (w > 1e-7 * w.max())
        return x, w, keep, [extra[i] for i in np.flatnonzero(keep)], evidence, tried
