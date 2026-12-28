"""Does the net find the whole answer when a signal can be told in two ways? A puzzle whose answer we know. No recordings needed.

A short, heavy chirp often fits two stories almost equally well: two similar holes that spin backwards, seen from above, or an unequal pair whose
orbit wobbles, seen from the side. The first story is wide and easy to hit. The second is a narrow corner with slightly better fits, and the first
version of rounds.py often missed it. Here each story is a smooth hill, so we can work out exactly how much it holds: the narrow one has 81% of the answer.
The quick sketch of the chirp mass is no help in this puzzle, just as it is none for heavy, faint pairs.

Usage: python two_stories.py SEED [SEED ...]      (about five seconds each)
"""
import sys
from types import SimpleNamespace

import numpy as np

from rounds import Net

# each story: height (ln likelihood); its middle and width in the cube (mass ratio, spin 1, its tilt, spin 2, its tilt, view, phase, angle between the spins);
# how the chirp mass leans on each of them; the chirp mass in the middle (ln), and how sharp it is there
WIDE = 26.5, np.array([0.6, 0.7, 0.15, 0.5, 0.35, 0.9, 0.2, 0.5]), np.array([0.3, 0.35, 0.15, 0.5, 0.35, 0.25, 0.18, 0.4]), np.array([0.1, 0, 0.2, 0, 0.1, 0, 0, 0]), np.log(80), 0.06
NARROW = 31.5, np.array([0.12, 0.8, 0.5, 0.6, 0.5, 0.62, 0.66, 0.3]), np.array([0.07, 0.2, 0.12, 0.3, 0.3, 0.1, 0.05, 0.25]), np.array([-0.8, 0.1, 0.5, 0, 0.1, 0.3, -0.5, 0]), np.log(108), 0.07


class Puzzle(Net):
    def __init__(self, seed):
        self.rng, self.span, self.least = np.random.default_rng(seed), (12.0, 240.0), np.log(1 / 20)
        self.cs, self.qs = np.linspace(-0.9, 0.9, 13), np.linspace(self.least, 0, 7)
        self.where, self.sharp = np.full((13, 7), np.log(90)), np.full((13, 7), 0.1)
        self.wide = self.draw_pool()
        self.wide /= self.wide.sum()
        self.like = SimpleNamespace(lnlike_and_metadata=self.fit, _max_lnl_marginalized=0, get_blob=lambda info: {})
        self.start_over()

    def sketch(self, par, mchirp, q, reach):
        return 0.0, 0.3, 0.0

    def binary(self, x, i, mchirp):
        return {"u": self.cube({k: x[k][i:i + 1] for k in ("lnq", "a1", "c1", "a2", "c2", "view", "phase", "between")}), "lnm": np.log(mchirp)}

    def hill(self, u, lnm, story):
        top, middle, width, lean, mass, sharp = story
        d = self.apart(u.copy(), middle)
        return top - 0.5 * ((d / width) ** 2).sum(1) - 0.5 * ((lnm - mass - d @ lean) / sharp) ** 2

    def fit(self, par):
        return float(np.logaddexp(self.hill(par["u"], par["lnm"], WIDE), self.hill(par["u"], par["lnm"], NARROW))[0]), None


def volume(story):
    """The evidence (ln) of one hill, worked out exactly, counted the way Net.weigh counts it."""
    top, middle, width, lean, mass, sharp = story
    g, total = np.linspace(0, 1, 20001), top + np.log(np.sqrt(2 * np.pi) * sharp) + 2 * mass + 2 * sharp ** 2 - np.log((200 ** 2 - 5 ** 2) / 2)
    for i in range(8):
        d = g - middle[i] if i < 6 else (g - middle[i] + 0.5) % 1 - 0.5
        total += np.log(np.trapezoid(np.exp(-0.5 * (d / width[i]) ** 2 + 2 * lean[i] * d), g))
    return total


if __name__ == "__main__":
    truth = np.logaddexp(volume(WIDE), volume(NARROW))
    print(f"the right answer: evidence {truth:.2f}, the narrow story holds {np.exp(volume(NARROW) - truth):.2f}")
    for seed in map(int, sys.argv[1:]):
        net = Puzzle(seed)
        x, w, _, _, evidence, tried = net.run(300, 14000)
        u, ok = net.cube(x), np.isfinite(x["lnl"])
        narrow = w[ok] @ np.exp(net.hill(u, x["lnm"], NARROW) - np.where(ok, x["lnl"], 0))[ok] / w.sum()
        print(f"seed {seed}: evidence {evidence:.2f}, narrow story {narrow:.2f}, worth {w.sum() ** 2 / (w ** 2).sum():.0f}, tried {tried}", flush=True)
