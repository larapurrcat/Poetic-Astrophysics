"""A net made of bell curves that is told where to look: a second way to answer the same question.

rounds.py finds out by itself where the good fits are. It cannot notice a place that none of its throws has ever hit, and a small, far place that it hits now
and then makes its answer jump. This net gets a map first. LVK has published thousands of samples for each merger, and they show where the good fits sit.
  1. We cover LVK's samples with bell curves: 24 for the main crowd and up to 24 for the pairs that wobble strongly and are seen from the side, because their good fits
     sit in narrow places. A second file can add a far island (GW230723 has one). One very broad bell lies over everything, in case the map has a hole.
  2. A lesson of 3,000 throws. What fits well there gets six bells more.
  3. The net is frozen, and only throws made after that count.
LVK decides only where we look. What a throw counts comes from the raw recording and our own noise curve: how well it fits, divided by how hard we looked there.
So a wrong map costs us time, but it does not pull the answer towards LVK.

Usage: python bells.py LVK.npz[,ISLAND.npz:LOW:HIGH:SHARE] RAW_DIR EVENT GPS CHIRP_MASS OUT_DIR --net ENOUGH [--most N] [--only LOW:HIGH] [measure.py's other options]
LVK.npz comes from lvk_samples.py. LOW and HIGH: chirp masses in suns, as heard on Earth. SHARE: the part of the first throws that goes to the island.
--only throws at one range of chirp masses. The map then comes from walkers (walk.py). The bells are wider, and the circles of the two angles are cut open where the map is empty.
corner.py puts the ranges together.
"""
import sys
import measure as M                                       # before numpy: it limits numpy to one core
import numpy as np
import rounds
from scipy.special import gammaln, logsumexp, ndtr, ndtri

LESSON, A_ROUND, AT_LEAST = 3000, 1000, 4000               # throws in the lesson, throws in a round that counts, and the fewest that count
BELLS, WIDER, TAIL = 24, 1.4, 8                            # bells for a crowd; how much wider (in variance) we make them than the crowd is; how heavy their tails are (Student's t)
ASIDE, ASIDE_SHARE = 24, 0.35                              # most bells for wobbling pairs seen from the side, and the part of the first throws they get
FAR_SHARE, FAR_TAIL, ISLAND_WIDER = 0.04, 4, 1.8           # the broad bell over everything, and how much wider the bells of an island are
SIZE = 9                                                   # eight properties that LVK's assumptions fill evenly, each stretched into a bell curve, and the chirp mass (ln)


def stretch(net, d):
    """LVK's samples in the coordinates of the net. If net.cuts is set, the circles of the two angles are cut open there."""
    view, cuts = np.cos(d["theta_jn"]), getattr(net, "cuts", None)
    phase, between = (d["phi_jl"] - np.pi * (view < 0), d["phi_12"]) if cuts is None else (d["phi_jl"] - cuts[0], d["phi_12"] - cuts[1])
    cube = np.stack([np.interp(np.log(d["mass_ratio"]), *net.lnq_curve[::-1]), d["a_1"] / 0.99, (np.cos(d["tilt_1"]) + 1) / 2, d["a_2"] / 0.99, (np.cos(d["tilt_2"]) + 1) / 2, (view + 1) / 2,
                     phase % rounds.ANGLES / rounds.ANGLES, between % rounds.ANGLES / rounds.ANGLES], 1)
    return np.c_[ndtri(cube.clip(1e-9, 1 - 1e-9)), np.log(d["chirp_mass"])]


def bell(z, middle, shape, tail=None):
    """Height (ln) of one bell curve at Z, with the heavier tails of Student's t if TAIL is given."""
    side = np.linalg.cholesky(shape)
    far = (np.linalg.solve(side, (z - middle).T) ** 2).sum(0)
    size = np.log(np.diag(side)).sum()
    if tail is None:
        return -0.5 * far - size - 0.5 * SIZE * np.log(2 * np.pi)
    return gammaln((tail + SIZE) / 2) - gammaln(tail / 2) - 0.5 * SIZE * np.log(tail * np.pi) - size - (tail + SIZE) / 2 * np.log1p(far / tail)


def cover(z, w, n, rng):
    """N bell curves that together have the shape of the crowd Z, in which each one counts W. Returns their shares, middles and shapes."""
    w = w / w.sum()
    middle, scale = w @ z, np.sqrt(w @ (z - w @ z) ** 2)
    x, worth = (z - middle) / scale, 1 / np.sum(w ** 2)
    away = [((x - x[rng.choice(len(x), p=w)]) ** 2).sum(1)]
    for _ in range(n - 1):                                             # start the bells far from each other
        p = w * np.min(away, 0)
        away.append(((x - x[rng.choice(len(x), p=p / p.sum())]) ** 2).sum(1))
    mine = np.exp(-0.5 * np.array(away))
    mine = mine / (mine.sum(0) + 1e-300) + 1e-3
    mine /= mine.sum(0)
    for _ in range(40):                                                # each point asks which bell it belongs to, then each bell moves to its points
        many = mine @ w
        mids = (mine * w) @ x / many[:, None]
        shapes = [(((x - m) * (part * w)[:, None]).T @ (x - m) * worth + 1.2 * np.eye(SIZE)) / (k * worth + 6) for m, part, k in zip(mids, mine, many)]
        share = np.maximum(many, 1e-6)
        share /= share.sum()
        height = np.array([np.log(s) + bell(x, m, c) for s, m, c in zip(share, mids, shapes)])
        mine = np.exp(height - logsumexp(height, 0))
    return share, mids * scale + middle, [c * np.outer(scale, scale) for c in shapes]


def throw(rng, net_of_bells, n):
    """N throws. NET_OF_BELLS: a list of (share, bells, how much wider, tail)."""
    z, part = np.empty((n, SIZE)), rng.choice(len(net_of_bells), n, p=[p[0] for p in net_of_bells])
    for a, (_, (share, mids, shapes), wider, tail) in enumerate(net_of_bells):
        k = np.flatnonzero(part == a)
        which = rng.choice(len(share), len(k), p=share / share.sum())
        for j in np.unique(which):
            i = k[which == j]
            step = rng.normal(size=(len(i), SIZE)) @ np.linalg.cholesky(shapes[j] * wider).T
            z[i] = mids[j] + step * np.sqrt(tail / rng.chisquare(tail, len(i)))[:, None]
    return z


def quiet(angle, counts):
    """Where on the circle the map is emptiest."""
    around = np.linspace(0, rounds.ANGLES, 72, endpoint=False)
    return around[np.argmin([counts @ np.exp(4 * np.cos(angle - a)) for a in around])]


def listen(net, z):
    """How well each throw fits the recording (ln likelihood), with a distance and a sky position that fit."""
    x, (lo, hi), cuts = {**net.uncube(ndtr(z[:, :8])), "lnm": z[:, 8].copy()}, np.log(net.span), getattr(net, "cuts", None)
    if cuts is not None:
        x["phase"], x["between"] = (x["phase"] + cuts[0] - np.pi * (x["view"] < 0)) % rounds.ANGLES, (x["between"] + cuts[1]) % rounds.ANGLES
    x["lnl"], extra = np.full(len(z), -np.inf), [None] * len(z)
    for i in np.flatnonzero((x["lnm"] > lo) & (x["lnm"] < hi)):
        try:
            par = net.binary(x, i, np.exp(x["lnm"][i]))
        except RuntimeError:
            continue
        x["lnl"][i], info = net.like.lnlike_and_metadata(par)
        if x["lnl"][i] > net.like._max_lnl_marginalized - 17:
            extra[i] = {**par, **net.like.get_blob(info)}
    return x, extra


def weigh(z, lnl, net_of_bells):
    """How well each throw fits, times what LVK's assumptions say, divided by how hard we looked there (ln). The evidence counts chirp masses from 5 to 200 suns, as in rounds.py."""
    looked = logsumexp([np.log(share) + logsumexp([np.log(s) + bell(z, m, c * wider, tail) for s, m, c in zip(*bells)], 0) for share, bells, wider, tail in net_of_bells], 0)
    usual = 2 * z[:, 8] - np.log((200 ** 2 - 5 ** 2) / 2) - 0.5 * (z[:, :8] ** 2).sum(1) - 4 * np.log(2 * np.pi)
    lnw = np.where(np.isfinite(lnl), lnl + usual - looked, -np.inf)
    return np.exp(lnw - lnw.max()), float(lnw.max() + np.log(np.mean(np.exp(lnw - lnw.max()))))


def first_net(net, files, say, wider=WIDER):
    """The map: bells over LVK's samples."""
    main, *islands = files.split(",")
    d = dict(np.load(main))
    z, rng, counts = stretch(net, d), net.rng, d.get("counts", np.ones(len(d["chi_p"])))
    side = (np.abs(np.cos(d["theta_jn"])) < 0.3) & (d["chi_p"] > 0.35)
    rest, there = np.flatnonzero(~side)[rng.permutation((~side).sum())[:9000]], counts[side].sum() / counts.sum()
    parts = [[0.0, cover(z[rest], counts[rest], int(np.clip(len(rest) // 40, 1, BELLS)), rng), wider, TAIL],
             [max(ASIDE_SHARE, there - 0.1), cover(z[side], counts[side], int(np.clip(side.sum() // 40, 2, ASIDE)), rng), wider, TAIL]]
    say(f"map: {len(z)} samples, {there:.3f} of them wobble strongly and are seen from the side")
    for name in islands:
        name, low, high, share = name.split(":")
        d = dict(np.load(name))
        there = (d["chirp_mass"] > float(low)) & (d["chirp_mass"] < float(high))
        y = stretch(net, {k: d[k][there] for k in ("theta_jn", "mass_ratio", "a_1", "a_2", "tilt_1", "tilt_2", "phi_jl", "phi_12", "chirp_mass")})
        parts.append([float(share), cover(y, np.ones(len(y)), max(1, len(y) // 40), rng), ISLAND_WIDER, TAIL])
        say(f"island: {len(y)} samples")
    everywhere = np.ones(1), np.r_[np.zeros(8), np.median(z[:, 8])][None], [np.diag(np.r_[np.ones(8), max(3 * z[:, 8].std(), 0.03) ** 2])]
    parts[0][0] = 1 - FAR_SHARE - sum(p[0] for p in parts)
    return parts + [[FAR_SHARE, everywhere, 1.0, FAR_TAIL]]


def run(net, files, enough, most=30000, say=print, only=None):
    if only:
        net.span = max(net.span[0], only[0]), min(net.span[1], only[1])
        d = dict(np.load(files))
        net.cuts = [quiet(d[k], d.get("counts", np.ones(len(d[k])))) for k in ("phi_jl", "phi_12")]      # no crowd gets cut in two
        say(f"the circles are cut open at {net.cuts[0]:.2f} and {net.cuts[1]:.2f}")
    wider = ISLAND_WIDER if only else WIDER
    net.f_ref = 20.0                                                   # LVK describes the spins at the moment the pair sings 20 Hz
    bells = first_net(net, files, say, wider)
    z = throw(net.rng, bells, LESSON)
    w, _ = weigh(z, listen(net, z)[0]["lnl"], bells)
    good = w > 1e-6
    bells = [[0.8 * share, *rest] for share, *rest in bells] + [[0.2, cover(z[good], np.sqrt(w[good]), 6, net.rng), wider, TAIL]]      # the rare finds made louder
    say(f"lesson: worth {w.sum() ** 2 / (w ** 2).sum():.0f}")
    places, catch, extra = [], [], []
    while True:
        places.append(throw(net.rng, bells, A_ROUND))
        x, e = listen(net, places[-1])
        catch.append(x)
        extra += e
        x, z = {k: np.concatenate([y[k] for y in catch]) for k in catch[0]}, np.concatenate(places)
        w, evidence = weigh(z, x["lnl"], bells)
        worth = w.sum() ** 2 / (w ** 2).sum()
        say(f"{len(w)} count, worth {worth:.0f}, biggest single share {w.max() / w.sum():.3f}, below zero {w[x['chi'] < 0].sum() / w.sum():.3f}, "
            f"clearly {w[x['chi'] < -0.1].sum() / w.sum():.3f}, evidence {evidence:.2f}")
        if worth >= enough and len(w) >= AT_LEAST or len(w) >= most:
            break
    keep = np.array([e is not None for e in extra]) & (w > 1e-7 * w.max())
    return x, w, keep, [extra[i] for i in np.flatnonzero(keep)], evidence, len(w) + LESSON


if __name__ == "__main__":
    files, only = sys.argv.pop(1), None
    if "--only" in sys.argv:
        i = sys.argv.index("--only")
        only = [float(x) for x in sys.argv[i + 1].split(":")]
        del sys.argv[i:i + 2]
    rounds.Net.run = lambda net, enough, most, say: run(net, files, enough, most, say, only)
    M.main()
