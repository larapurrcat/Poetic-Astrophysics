"""Vetting check 1 (sky): can both signals come from one point in the sky?

Reads LVK's official sky maps (multi-order HEALPix FITS from the GWTC-6.0 Archived_Skymaps tarball) for the
two events and computes, for every combination of waveform models,
    B_sky = 4 pi * integral p1(n) p2(n) dn
which is 1 on average for unrelated events and larger when the maps agree. The chance comparison turns the
second map around the Earth's axis: an unrelated merger could have arrived at any time of day, which moves
its map in right ascension and changes nothing else.

usage: python sky.py SKYMAP_DIR EVENT1 EVENT2 OUT.json
"""

import glob, json, os, sys
import numpy as np, healpy as hp
from astropy.table import Table

NSIDE = 256


def load(path):
    """multi-order map -> flat nside=256 nested map of probability density (1/sr), normalised"""
    t = Table.read(path)
    uniq = np.asarray(t["UNIQ"]).astype(np.int64)
    dens = np.asarray(t["PROBDENSITY"], float)
    order = (np.log2(uniq // 4) // 2).astype(int)
    ipix = uniq - 4 * 4**order
    top = int(np.log2(NSIDE))
    out = np.zeros(hp.nside2npix(NSIDE))
    fine = np.zeros_like(out)
    for o in np.unique(order):
        s = order == o
        if o <= top:
            n = 4 ** (top - o)
            out[(ipix[s][:, None] * n + np.arange(n)).ravel()] = np.repeat(dens[s], n)
        else:  # finer than nside=256: average the children
            n = 4 ** (o - top)
            np.add.at(fine, ipix[s] // n, dens[s] / n)
    out += fine
    return out / (out.sum() * hp.nside2pixarea(NSIDE))


def area90(m):
    s = np.sort(m)[::-1]
    k = np.searchsorted(np.cumsum(s) * hp.nside2pixarea(NSIDE), 0.9) + 1
    return k * hp.nside2pixarea(NSIDE, degrees=True), s[k - 1]


if __name__ == "__main__":
    d, e1, e2, out = sys.argv[1:5]
    maps = {}
    for e in (e1, e2):
        for p in sorted(glob.glob(os.path.join(d, f"*{e}*Skymap*.fits.gz"))):
            maps[e, os.path.basename(p).split(e + "-")[1].split("_Skymap")[0]] = load(p)
    pix = hp.nside2pixarea(NSIDE)
    npix = hp.nside2npix(NSIDE)
    theta, phi = hp.pix2ang(NSIDE, np.arange(npix), nest=True)
    alphas = np.linspace(0, 2 * np.pi, 720, endpoint=False)
    rot = [hp.ang2pix(NSIDE, theta, phi - a, nest=True) for a in alphas]
    res = dict(event1=e1, event2=e2, nside=NSIDE, combos=[])
    for (a, la), m1 in maps.items():
        if a != e1:
            continue
        for (b, lb), m2 in maps.items():
            if b != e2:
                continue
            B = 4 * np.pi * (m1 * m2).sum() * pix
            Bn = np.array([4 * np.pi * (m1 * m2[r]).sum() * pix for r in rot])
            A1, t1 = area90(m1)
            A2, t2 = area90(m2)
            both = ((m1 >= t1) & (m2 >= t2)).sum() * hp.nside2pixarea(NSIDE, degrees=True)
            res["combos"].append(
                dict(
                    model1=la,
                    model2=lb,
                    B_sky=B,
                    log10_B_sky=np.log10(B),
                    frac_rotations_at_least_this_good=float((Bn >= B).mean()),
                    rotations_median_B=float(np.median(Bn)),
                    rotations_max_B=float(Bn.max()),
                    area90_1=A1,
                    area90_2=A2,
                    area90_both=both,
                )
            )
    json.dump(res, open(out, "w"), indent=1)
    for c in res["combos"]:
        print(
            f"{c['model1'][4:]:28s} x {c['model2'][4:]:28s} B_sky {c['B_sky']:6.2f}  random rotations at least this good {c['frac_rotations_at_least_this_good']:.3f} (median {c['rotations_median_B']:.2f}, max {c['rotations_max_B']:.1f})  90% areas {c['area90_1']:.0f}, {c['area90_2']:.0f}, shared {c['area90_both']:.0f} sq deg"
        )
