"""Check 3, second part: is the agreement in sky position, orientation and phase special, or would any pair do?

Masses and spins stay fixed at points drawn from the joint analysis. The second recording's sky map is turned
around the Earth's axis by a random angle and its phase is shifted by a random angle, which breaks any real
agreement and keeps everything else. The statistic is the evidence for one shared source, averaged over the
four lens shifts. The output is the share of scrambled versions that do at least as well as the real data.

usage: python scramble.py PE_1.h5 STRAIN_1 PE_2.h5 STRAIN_2 JOINT.npz OUT.json [--points 4] [--turns 160]
"""

import argparse
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")  # one thread per worker process, set before numpy loads
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import json
import multiprocessing as mp

import numba as nb
import numpy as np

import joint
from joint import FAST, N_PHASE, N_PSI, TABLE, FastRecording, Recording, _grid

SCALE = 70.0  # only keeps the numbers in range


@nb.njit(fastmath=True)
def _shared(z, norm, n_time, offset, response, location, gmst, table, place, share, turns, out):
    """out[turn, phase shift]: likelihood of recording 2 averaged over what recording 1 allows."""
    grid = np.empty((N_PSI, N_PHASE))
    for s in range(len(turns)):
        for i in range(len(place)):
            _grid(
                z, norm, n_time, offset, response, location, gmst, place[i, 0], place[i, 1] + turns[s], place[i, 2], table, grid
            )
            if grid.max() < SCALE - 25:
                continue
            for k in range(N_PSI):
                for a in range(N_PHASE):
                    p = share[i, k, a]
                    if p > 1e-6:
                        for b in range(N_PHASE):
                            out[s, b] += p * np.exp(grid[k, (a + b) % N_PHASE] - SCALE)


def second(job):
    shape, turns, place, share = job
    f = FAST[2]
    z, norm = f.filter(*shape)
    out = np.zeros((len(turns), N_PHASE))
    _shared(z, norm, f.n_time, f.offset, f.response, f.location, f.gmst, TABLE, place, share, turns, out)
    return out / len(place)


def one_point(shape, turns, n, procs, rng):
    from nautilus import Sampler

    def lnl(c):
        return float(FAST[1].lnl(np.r_[shape, 2 * c[0] - 1, 2 * np.pi * c[1], np.arcsin(2 * c[2] - 1)]))

    s = Sampler(lambda c: c, lnl, n_dim=3, n_live=400, seed=int(rng.integers(1 << 30)))
    s.run(verbose=False, n_eff=4000, timeout=60)
    c, ln_w, _ = s.posterior()
    w = np.exp(ln_w - ln_w.max())
    c = c[rng.choice(len(w), n, p=w / w.sum())]
    place = np.column_stack([2 * c[:, 0] - 1, 2 * np.pi * c[:, 1], np.arcsin(2 * c[:, 2] - 1)])
    share = np.array([FAST[1].grid(np.r_[shape, p]) for p in place])
    share = np.exp(share - share.max((1, 2), keepdims=True))
    share /= share.sum((1, 2), keepdims=True)
    with mp.get_context("fork").Pool(procs) as pool:
        r = np.concatenate(pool.map(second, [(shape, t, place, share) for t in np.array_split(turns, procs * 4)]))
    quarter = N_PHASE // 4
    stat = sum(np.roll(r, -k * quarter, axis=1) for k in range(4))[:, :quarter]
    return float(np.mean(stat[1:] >= stat[0, 0]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in "pe1 strain1 pe2 strain2 joint out".split():
        p.add_argument(name)
    p.add_argument("--points", type=int, default=4), p.add_argument("--turns", type=int, default=160)
    p.add_argument("--samples", type=int, default=1000), p.add_argument("--procs", type=int, default=4)
    a = p.parse_args()
    FAST.update({1: FastRecording(Recording(a.pe1, a.strain1)), 2: FastRecording(Recording(a.pe2, a.strain2))})
    rng, file = np.random.default_rng(11), np.load(a.joint)
    w = np.exp(file["lnw_any"] - file["lnw_any"].max())
    shapes = file["x_any"][rng.choice(len(w), a.points, p=w / w.sum()), :4]
    turns = np.concatenate([[0.0], rng.uniform(0, 2 * np.pi, a.turns)])
    result = []
    for shape in shapes:
        result.append(
            dict(chirp_mass_q_spins=shape.tolist(), share_at_least_as_good=one_point(shape, turns, a.samples, a.procs, rng))
        )
        print(np.round(shape, 3), f"scrambles at least as good: {result[-1]['share_at_least_as_good']:.3f}", flush=True)
    json.dump(result, open(a.out, "w"), indent=1)
