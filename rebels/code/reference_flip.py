"""Why the reference wave of heavy backwards pairs must not be made with XPHM.

A pair whose spins point exactly against its orbit does not wobble. We always see the same face of it, so its wave turns the same way round from the first note to
the last. XHM, the recipe for pairs that do not wobble, says so. XPHM, the recipe for pairs that do, should agree. But when the spins are about as strong as the orbit,
the balance between the two can tip on the way, and at that note XPHM turns the whole wave over, as if we suddenly saw the pair from behind. With the smallest
sideways spin that does not happen.

Usage: python reference_flip.py       (the pair is the reference that cogwheel chose for GW240408_081753)
"""
import measure as M                                                # before numpy: it limits numpy to one core
import numpy as np
from cogwheel import waveform

NOTES = np.arange(20, 130, 0.25)
PAIR = dict(m1=112.3, m2=22.5, d_luminosity=200.0, iota=1.0, phi_ref=0.0, f_ref=20.0, l1=0.0, l2=0.0, s1y_n=0.0, s2x_n=0.0, s2y_n=0.0)


def turns(approximant, commands, spin, sideways=0.0):
    """The notes at which the overtones with m = 2 and m = 3 change the way they turn."""
    make = waveform.WaveformGenerator(("H", "L"), 1396599491.7, 0.0, approximant, lalsimulation_commands=commands)
    h = make.get_hplus_hcross(NOTES, dict(PAIR, s1z=spin, s2z=spin, s1x_n=sideways), by_m=True)
    left = np.abs(h[:, 0] + 1j * h[:, 1]) > np.abs(h[:, 0] - 1j * h[:, 1])
    return {f"m = {m}": [float(x) for x in NOTES[1:][left[k][1:] != left[k][:-1]]] for k, m in enumerate(make.m_arr) if m in (2, 3)}


if __name__ == "__main__":
    print("Notes (Hz) at which the wave of a 112 + 22 sun pair turns over:")
    for spin in (0.5, -0.3, -0.6, -0.777, -0.95):
        print(f"spins {spin:+.2f}: XHM {turns('IMRPhenomXHM', (), spin)} | XPHM {turns('IMRPhenomXPHM', M.LVK, spin)} | XPHM, sideways spin 0.01 {turns('IMRPhenomXPHM', M.LVK, spin, 0.01)}")
