"""The big sum, done again by throwing darts.

How much a binary counts depends on how well it fits, added up over every distance, every direction in the sky, every angle and every moment of the merger. cogwheel does
that sum with a clever shortcut: it finds out by itself where to look. If the shortcut missed something for one kind of pair, say those seen from the side, our answer would lean
the other way, and nothing in the output would tell. So this does the sum once more, the plain way. For a few binaries of a finished run it throws DARTS darts: random moments, a
random direction that suits them, random angles. The distance is a sum we can simply do. Shared with cogwheel are only the waves, the recording and the assumption about distance.
If both agree for every kind of pair, the shortcut is fine.

Then it takes our own answer apart in the same way. It draws EACH pairs from every part of the answer (clearly backwards, a little backwards, forwards), throws the darts for them, and lets every
part count by the darts' fits instead of cogwheel's. That gives the chances again, with a sum that owes nothing to the shortcut.

cogwheel's sum is a throw of dice itself, so we repeat it four times. Now and then one of the four misses the peak. That is why we take the average of the four fits, not of their logarithms.

Usage: python darts.py RAW_DIR RUN_DIR GPS CHIRP_MASS OUT.json [EACH [DARTS [ISLAND]]]
RUN_DIR is what measure.py wrote. EACH: pairs from every part (50). DARTS for each pair (1,000,000). ISLAND (suns, as heard on Earth): list the pairs with a chirp mass above that separately.
OUT.json gets the summary for each event, OUT.csv next to it every single pair.
"""
import csv, json, os, pathlib, sys
import measure as M                                       # before numpy: it limits numpy to one core
import lal, lalsimulation as ls
import numpy as np
from cogwheel import waveform
from cogwheel.likelihood.marginalization.lookup_table import d_luminosity_priors
from scipy.interpolate import CubicSpline, RegularGridInterpolator
from scipy.special import logsumexp

FINE, FINER, REACH, A_THROW = 4, 8, 0.16, 200_000         # steps between two samples of the recording, and between two of those (0.015 ms), moments we try (s to either side of the usual one), darts at a time
SNR, FAR = np.linspace(-3, 60, 631), np.linspace(np.log(3), np.log(1e6), 200)      # grid for the sum over distance: loudness, and the distance (ln) that fits best. It must reach beyond the loudest signal


class Plain:
    def __init__(self, ev, dets, like):
        self.ev, self.dets, self.rng = ev, dets, np.random.default_rng(1)
        self.make = waveform.WaveformGenerator.from_event_data(ev, "IMRPhenomXPHM", lalsimulation_commands=M.LVK)
        self.weight = ev.wht_filter ** 2 * np.asarray(like.asd_drift)[:, None] ** -2.0
        self.step = 1 / (FINE * 2 * (len(ev.frequencies) - 1) * ev.df)
        site = [lal.cached_detector_by_prefix[d + "1"] for d in dets]
        self.where, self.arms = [np.array(s.location) / lal.C_SI for s in site], [np.array(s.response, float) for s in site]
        line = self.where[0] - self.where[1]                            # from the second detector to the first (light seconds)
        self.apart = np.linalg.norm(line)
        a = line / self.apart
        b = np.cross(a, [0, 0, 1.0]) / np.linalg.norm(np.cross(a, [0, 0, 1.0]))
        self.frame = a, b, np.cross(a, b)
        # the sum over distance: loudness SNR and best distance D0 say all. Here is a table of ln of the average of exp(SNR^2 (D0/D - (D0/D)^2 / 2 - 1/2))
        d = np.geomspace(1, like.coherent_score.lookup_table.d_luminosity_max, 6000)
        p = d_luminosity_priors["comoving"](d)
        p /= np.trapezoid(p, d)
        table = [[np.log(np.trapezoid(p * np.exp(s * abs(s) * np.exp(y) / d - 0.5 * (s * np.exp(y) / d) ** 2 - 0.5 * max(s, 0) ** 2), d)) for y in FAR] for s in SNR]
        self.distance = RegularGridInterpolator((SNR, FAR), table)

    def response(self, to, psi, arms):
        """How strongly a detector feels + and x from the direction TO (seen from the turning Earth), as LAL defines it."""
        up, turn = np.arcsin(to[2].clip(-1, 1)), np.arctan2(-to[1], to[0])
        sg, cg, sd, cd, sp, cp = *(f(x) for x in (turn, up, psi) for f in (np.sin, np.cos)),
        x = np.array([-cp * sg - sp * cg * sd, -cp * cg + sp * sg * sd, sp * cd])
        y = np.array([sp * sg - cp * cg * sd, sp * cg + cp * sg * sd, cp * cd])
        ax, ay = arms @ x, arms @ y
        return np.array([(x * ax - y * ay).sum(0), (x * ay + y * ax).sum(0)])

    def fit(self, par, darts):
        """Ln likelihood of one binary, averaged over everything but the binary itself. Returns it and how many independent darts it is worth."""
        ev, use = self.ev, self.ev.fslice
        h = self.make.get_hplus_hcross(ev.frequencies[use], {**par, "phi_ref": 0.0, "d_luminosity": 1.0}, by_m=True)       # (overtone, + and x, note), at 1 Mpc
        m, n = np.array(self.make.m_arr), 2 * FINE * (len(ev.frequencies) - 1)
        coarse = int(round(ev.tcoarse / self.step)) + np.arange(-int(REACH / self.step), int(REACH / self.step) + 1)
        fine, step = np.arange((len(coarse) - 1) * FINER + 1) / FINER + coarse[0], self.step / FINER
        heard = []                                                      # each overtone against the recording, for every moment
        for strain, weight in zip(ev.strain, self.weight):
            s = np.zeros((*h.shape[:2], n), complex)
            s[..., use] = 4 * ev.df * h.conj() * (strain * weight)[use]
            heard.append(CubicSpline(coarse, np.fft.ifft(s)[..., coarse % n] * n, axis=-1)(fine))
        power = 4 * ev.df * np.einsum("mpf,nqf,df->dmpnq", h.conj(), h, self.weight[:, use])
        main, aim = list(m).index(2), []
        for z, w in zip(heard[:2], power):                             # aim at the moments when the first two detectors hear the main overtone best
            w = w[main, :, main] + 0.02 * np.trace(w[main, :, main]).real * np.eye(2)
            loud = 0.35 * np.einsum("pt,pq,qt->t", z[main].conj(), np.linalg.inv(w), z[main]).real
            p = np.exp(loud - loud.max()) + 1e-5
            aim.append(p / p.sum())
        out, rng = [], self.rng
        for _ in range(int(np.ceil(darts / A_THROW))):
            i, j = (rng.choice(len(p), A_THROW, p=p) for p in aim)
            first, second = (x + rng.uniform(-0.5, 0.5, A_THROW) for x in (i, j))        # anywhere within a step. At the edge of what light allows, whole steps are too coarse
            good = np.abs(first - second) * step < self.apart            # light needs 10 ms between the two LIGO detectors. No signal is later than that
            i, j, first, second = i[good], j[good], first[good], second[good]
            c, a = (second - first) * step / self.apart, rng.uniform(0, 2 * np.pi, len(i))        # the delay fixes a ring in the sky. A is the place on the ring
            to = sum(np.outer(v, x) for v, x in zip(self.frame, (c, np.sqrt(1 - c ** 2) * np.cos(a), np.sqrt(1 - c ** 2) * np.sin(a))))
            psi, turn = rng.uniform(0, np.pi, len(i)), np.exp(1j * np.outer(m, rng.uniform(0, 2 * np.pi, len(i))))
            dh, hh = 0, 0
            for k, (z, w) in enumerate(zip(heard, power)):
                f = self.response(to, psi, self.arms[k])
                t = i if k == 0 else j if k == 1 else np.rint(first + (self.where[0] - self.where[k]) @ to / step).astype(int).clip(0, len(fine) - 1)
                dh = dh + np.einsum("mpj,mj,pj->j", z[..., t], turn.conj(), f).real
                hh = hh + np.einsum("mnj,mj,nj->j", np.einsum("mpnq,pj,qj->mnj", w, f, f), turn.conj(), turn).real
            snr = dh / np.sqrt(hh)
            lnl = self.distance(np.stack([snr.clip(SNR[0], SNR[-1]), np.log(hh / np.maximum(np.abs(dh), 1e-9)).clip(FAR[0], FAR[-1])], 1)) + 0.5 * np.maximum(snr, 0) ** 2
            out.append(lnl - np.log(aim[0][i]) - np.log(aim[1][j]))
        out, thrown = np.concatenate(out), int(np.ceil(darts / A_THROW)) * A_THROW
        w = np.exp(out - out.max())
        return logsumexp(out) - np.log(thrown) + 2 * np.log(step) - np.log(2 * self.apart), w.sum() ** 2 / (w ** 2).sum()


    def check(self, par, darts=5):
        """The same dart by our formulas and by cogwheel's exact likelihood: the largest relative difference in overlap and power. It should be tiny."""
        ev, use, rng, worst = self.ev, self.ev.fslice, np.random.default_rng(3), 0
        f, m, gmst = ev.frequencies[use], np.array(self.make.m_arr), lal.GreenwichMeanSiderealTime(ev.tgps)
        h = self.make.get_hplus_hcross(f, {**par, "phi_ref": 0.0, "d_luminosity": 1.0}, by_m=True)
        for _ in range(darts):
            to, psi, phi, t = rng.normal(size=3), rng.uniform(0, np.pi), rng.uniform(0, 2 * np.pi), ev.tcoarse + rng.uniform(-0.02, 0.02)
            to /= np.linalg.norm(to)
            arrive = [t + (self.where[0] - x) @ to for x in self.where]
            ours = np.array([np.einsum("mpf,p,m->f", h, self.response(to[:, None], np.array([psi]), a)[:, 0], np.exp(1j * m * phi)) * np.exp(-2j * np.pi * f * x) for a, x in zip(self.arms, arrive)])
            theirs = self.make.get_strain_at_detectors(f, {**par, "ra": (gmst + np.arctan2(to[1], to[0])) % (2 * np.pi), "dec": np.arcsin(to[2]), "psi": psi, "phi_ref": phi, "d_luminosity": 1.0,
                                                           "t_geocenter": t - ev.tcoarse + self.where[0] @ to})
            a, b = (np.array([(x.conj() * (ev.strain * self.weight)[:, use]).sum(1).real, (np.abs(x) ** 2 * self.weight[:, use]).sum(1)]) for x in (ours, theirs))
            worst = max(worst, (np.abs(a - b) / np.abs(b).max(1, keepdims=True)).max())
        return worst


def kind(d, i, island):
    p = [float(d[k][i]) for k in ("iota", "s1x_n", "s1y_n", "s1z", "s2x_n", "s2y_n", "s2z", "m1", "m2", "f_ref")]
    view, _, tilt1, tilt2, _, a1, a2 = ls.SimInspiralTransformPrecessingWvf2PE(*p, 0.0)
    q = p[8] / p[7]
    wobble = max(a1 * np.sin(tilt1), q * (4 * q + 3) / (4 + 3 * q) * a2 * np.sin(tilt2))          # known as chi_p
    return "island" if island and d["mchirp"][i] > float(island) else "from the side, wobbling" if abs(np.cos(view)) < 0.3 and wobble > 0.35 else "usual"


def main(raw, run, gps, mchirp, out, each="50", darts="1000000", island=None):
    r, d = json.load(open(pathlib.Path(run) / "result.json")), dict(np.load(pathlib.Path(run) / "samples.npz"))
    low = {**dict.fromkeys("HLV", 20.0), **dict(zip(r["detectors"], r["lowest note (Hz)"]))}
    ev, dets, _ = M.load(raw, r["event"], float(gps), r["detectors"], ",".join(str(low[x]) for x in "HLV"))
    like = M.set_up(ev, float(mchirp)).likelihood
    plain, w, chi, rng = Plain(ev, dets, like), d["weights"] / d["weights"].sum(), d["chi_eff"], np.random.default_rng(2)
    pair = lambda i: {k: float(d[k][i]) for k in ("m1", "m2", "s1z", "s2z", "s1x_n", "s1y_n", "s2x_n", "s2y_n", "iota", "f_ref")} | {"l1": 0.0, "l2": 0.0}
    for i in rng.choice(len(w), 100, p=w):
        like.lnlike_and_metadata(pair(i))                              # cogwheel learns where to look from the binaries it has seen
    same = plain.check(pair(int(np.argmax(w))))
    print("a dart by our formulas and by cogwheel's exact ones differ by", f"{same:.1e}", flush=True)
    assert same < 1e-3
    parts, rows = {"clearly backwards": chi < -0.1, "a little backwards": (chi >= -0.1) & (chi < 0), "forwards": chi >= 0}, []
    for name, inside in parts.items():
        picked, times = np.unique(rng.choice(np.flatnonzero(inside), int(each), p=w[inside] / w[inside].sum()), return_counts=True)        # a heavy one may come up more than once
        for i, n in zip(picked, times):
            four = np.array([like.lnlike_and_metadata(pair(i))[0] for _ in range(4)])
            lnl, worth = plain.fit(pair(i), float(darts))
            rows.append({"event": r["event"], "sample": int(i), "part": name, "times": int(n), "kind": kind(d, i, island), "chi_eff": round(float(chi[i]), 2), "chirp mass": round(float(d["mchirp"][i]), 2),
                         "in the run": round(float(d["lnl_marginalized"][i]), 2), **{f"cogwheel {k + 1}": round(float(x), 2) for k, x in enumerate(four)}, "darts": round(float(lnl), 2), "independent darts": int(worth),
                         "difference": round(float(lnl - logsumexp(four) + np.log(4)), 2)})
            print(*rows[-1].values(), flush=True)
    # In our first runs the universe stood still, and LVK's distances came in afterwards. Their fits are lower by about 3, and the weight that belongs to them is weights_flat
    first = np.median([x["cogwheel 1"] - x["in the run"] for x in rows]) > 1
    old = d["weights_flat"] / d["weights_flat"].sum() / np.maximum(w, 1e-300) if first else np.ones(len(w))
    share, factors = {k: float(w[inside].sum()) for k, inside in parts.items()}, {}
    for name in parts:
        x = [(old[z["sample"]] * np.exp(z["darts"] - z["in the run"]), z["times"]) for z in rows if z["part"] == name]
        f = np.repeat(*map(np.array, zip(*x)))
        factors[name] = rng.choice(f, (4000, len(f))).mean(1) if len(f) else np.zeros(4000)             # the average, with its scatter
        factors[name][0] = f.mean() if len(f) else 0
    new = np.array([share[k] * factors[k] for k in parts])
    new /= new.sum(0)
    chance = {"backwards at all": new[0] + new[1], "clearly backwards": new[0]}
    kinds = {k: [x["difference"] for x in rows if x["kind"] == k] for k in sorted({x["kind"] for x in rows}, reverse=True)}
    res = json.load(open(out)) if os.path.exists(out) else {}
    res[r["event"]] = {"darts for each pair": int(float(darts)), "pairs": len(rows), "one dart, ours against cogwheel's exact calculation": float(f"{same:.1e}"), "our run": {k: r[k] for k in chance},
                       "with the darts' fits": {k: round(float(x[0]), 4) for k, x in chance.items()}, "error of that": {k: round(float(x.std()), 4) for k, x in chance.items()},
                       "darts minus cogwheel (ln likelihood)": {k: {"pairs": len(x), "average": round(float(np.mean(x)), 2), "scatter": round(float(np.std(x)), 2)} for k, x in kinds.items()}}
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res[r["event"]], indent=1))
    every = pathlib.Path(out).with_suffix(".csv")
    others = [x for x in csv.DictReader(open(every)) if x["event"] != r["event"]] if every.exists() else []
    with open(every, "w", newline="") as fh:
        table = csv.DictWriter(fh, rows[0].keys())
        table.writeheader()
        table.writerows(others + rows)


if __name__ == "__main__":
    main(*sys.argv[1:])
