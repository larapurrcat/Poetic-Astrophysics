"""Relative detectability of a binary as a function of chi_eff, per primary-mass window.
P_det(chi | window) is proportional to (found injections with that chi) / (reference density of chi),
using the same reweighted injections as sel_fit.py. Saved on the census grid for the null test.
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
    # found count per chi bin, divided by the reference expectation per bin (1/ref weights)
    h, _ = np.histogram(inj["chi"][m], bins=edges, weights=1.0 / inj["ref"][m])
    n, _ = np.histogram(inj["chi"][m], bins=edges)
    pd = np.where(n > 30, h, np.nan)
    pd /= np.nanmax(pd[(cent > -0.5) & (cent < 0.5)])
    out[name] = pd
    print(name, " ".join(f"{c:+.2f}:{p:.2f}" for c, p in zip(cent, pd) if -0.55 < c < 0.55))
np.savez(sys.argv[2], centers=cent, **out)
