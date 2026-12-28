"""The same sum as cogwheel's, only faster. It changes no answer.

For every binary cogwheel adds up about a hundred thousand ways to place it (sky position, orbital phase), and for each one it
looks up a table that adds up all distances. That table is a smooth surface through 256 x 128 points (a cubic spline). scipy reads
it point by point with a general routine, which took a third of our computing time. This reads the same surface with compiled code.

Used by measure.py. Test:  python quick_table.py       compares both on random points
"""
import numba
import numpy as np
from cogwheel.likelihood.marginalization import base, lookup_table
from scipy.interpolate import BSpline


def pieces(knots):
    """The cubic pieces of a spline: for every interval between two knots, the four curves that live there as powers of the distance to its left knot."""
    n = len(knots) - 4
    out = np.zeros((n, 4, 4))
    curves = BSpline(knots, np.eye(n), 3)
    for i in range(3, n):
        for p, by in enumerate((1, 1, 2, 6)):
            out[i, :, p] = curves(knots[i], nu=p)[i - 3:i + 1] / by
    return out


@numba.njit(cache=True, inline="always")
def interval(knots, x, start, steps, last):
    i = min(max(int((x - start) * steps) + 2, 3), last)
    while i < last and knots[i + 1] <= x:
        i += 1
    while i > 3 and knots[i] > x:
        i -= 1
    return i


@numba.njit(cache=True, inline="always")
def power(p, a, u):
    return p[a, 0] + u * (p[a, 1] + u * (p[a, 2] + u * p[a, 3]))


@numba.njit(cache=True, fastmath=True)
def fits(dh, hh):
    """How well every placement fits (ln likelihood at its best distance), and the best of them."""
    out = 0.5 * dh * dh / hh
    return out, out.max()


@numba.njit(cache=True)
def weigh(dh, hh, prior, drop, farthest, reach, usual, tx, ty, c, px, py):
    """Every placement (sky position, phase) that fits almost as well as the best one: its weight (ln), its indices, whether the wave has to be flipped."""
    fit, best = fits(dh, hh)
    line = best - drop
    count = 0
    for i in range(fit.shape[0]):
        for j in range(fit.shape[1]):
            count += fit[i, j] > line
    lnw, sky, phase, flip = np.empty(count), np.empty(count, np.int64), np.empty(count, np.int64), np.empty(count, np.bool_)
    x0, x1, y0, y1, nx, ny = tx[3], tx[-4], ty[3], ty[-4], len(tx) - 5, len(ty) - 5
    fast_x, fast_y, k = nx / (x1 - x0), ny / (y1 - y0), 0
    for i in range(fit.shape[0]):
        lnp = np.log(prior[i])
        for j in range(fit.shape[1]):
            if fit[i, j] > line:
                d, size = float(dh[i, j]), np.sqrt(float(hh[i, j]))
                r = d / size
                x, y = np.log(size / (farthest * (reach + abs(r)))), r / (usual + abs(r))
                # the height of the surface at (x, y): 4 x 4 pieces overlap there
                x, y = min(max(x, x0), x1), min(max(y, y0), y1)
                a, b = interval(tx, x, x0, fast_x, nx), interval(ty, y, y0, fast_y, ny)
                u, v, p, q = x - tx[a], y - ty[b], px[a], py[b]
                q0, q1, q2, q3, height = power(q, 0, v), power(q, 1, v), power(q, 2, v), power(q, 3, v), 0.0
                for m in range(4):
                    height += power(p, m, u) * (c[a - 3 + m, b - 3] * q0 + c[a - 3 + m, b - 2] * q1 + c[a - 3 + m, b - 1] * q2 + c[a - 3 + m, b] * q3)
                sky[k], phase[k], flip[k], lnw[k] = i, j, d < 0, height + 0.5 * r * r + lnp
                k += 1
    return lnw, sky, phase, flip


def quickly(self, dh_qo, hh_qo, sky_prior):
    """Stands in for cogwheel's _get_lnnumerators_important_flippsi."""
    table = self.lookup_table
    if not hasattr(table, "pieces"):
        tx, ty, c = table._interpolated_table.tck
        table.pieces = tx, ty, c.reshape(len(tx) - 4, len(ty) - 4), pieces(tx), pieces(ty)
    lnw, sky, phase, flip = weigh(dh_qo, hh_qo, sky_prior, self.DLNL_THRESHOLD, table.d_luminosity_max, table._SIGMAS, table._Z0, *table.pieces)
    return lnw - np.log(self._nphi), (sky, phase), flip


slowly = base.BaseCoherentScoreHM._get_lnnumerators_important_flippsi


def install():
    base.BaseCoherentScoreHM._get_lnnumerators_important_flippsi = quickly


def main():
    import time
    from types import SimpleNamespace
    rng, table = np.random.default_rng(1), lookup_table.LookupTable("comoving", 15000.0)
    fake = SimpleNamespace(lookup_table=table, DLNL_THRESHOLD=12.0, _nphi=128)
    for loud in (6, 10, 25):
        hh = (rng.uniform(300, 30000, (2000, 128)) * loud) ** 2
        dh = (rng.normal(0, 0.4 * loud, hh.shape) * np.sqrt(hh)).astype(np.float32)
        hh, prior = hh.astype(np.float32), rng.random(2000)
        quickly(fake, dh[:2], hh[:2], prior[:2])
        t0 = time.time(); a = slowly(fake, dh, hh, prior)
        t1 = time.time(); b = quickly(fake, dh, hh, prior)
        t2 = time.time()
        same = np.array_equal(a[1][0], b[1][0]) and np.array_equal(a[1][1], b[1][1]) and np.array_equal(a[2], b[2])
        print(f"loudness {loud}: {len(a[0])} placements, same ones: {same}, largest difference in ln weight {np.abs(a[0] - b[0]).max() if same else np.nan:.1e}, "
              f"{1e3 * (t1 - t0):.1f} ms before, {1e3 * (t2 - t1):.1f} ms now")


if __name__ == "__main__":
    main()
