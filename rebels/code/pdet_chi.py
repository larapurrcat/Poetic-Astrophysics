"""Relative detectability of a binary as a function of chi_eff, per primary-mass window.
P_det(chi | window) is proportional to (weight of the found injections with that chi) / (reference density of chi),
using the same weighted injections as sel_fit.py. Saved on the census grid for the null test.
Usage: python pdet_chi.py INJECTIONS.hdf OUT.npz"""
import sys
import numpy as np
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sel_fit as S

inj = S.load_injections(sys.argv[1])
edges = np.linspace(-1, 1, 41)
cent = 0.5 * (edges[1:] + edges[:-1])
out = {}
for k, name in enumerate(S.NAMES):
    m = inj["win"] == k
    # found weight per chi bin, divided by the reference expectation per bin; a bin counts if it is worth 30 equal injections
    w = inj["w"][m]
    h, _ = np.histogram(inj["chi"][m], bins=edges, weights=w / inj["ref"][m])
    a, _ = np.histogram(inj["chi"][m], bins=edges, weights=w)
    b, _ = np.histogram(inj["chi"][m], bins=edges, weights=w ** 2)
    pd = np.where(a ** 2 > 30 * b, h, np.nan)
    pd /= np.nanmax(pd[(cent > -0.5) & (cent < 0.5)])
    out[name] = pd
    print(name, " ".join(f"{c:+.2f}:{p:.2f}" for c, p in zip(cent, pd) if -0.55 < c < 0.55))
np.savez(sys.argv[2], centers=cent, **out)
