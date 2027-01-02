"""Was a detector louder than usual in the seconds before a merger?

Usage: python noise_near.py RAW_DIR EVENT GPS OUT.json [LOWEST_NOTES, such as 20,30,20 for H,L,V]
For every detector and band of notes: the energy in each second from 15 s before to 15 s after the merger, over the average of the
calm stretch around it (more than 10 s before and more than 5 s after). Pure chance moves one second of the lowest band by about 0.2.
The merger itself adds energy to the last second or two.
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import measure as M                                               # before numpy: it limits numpy to one core
import numpy as np

BANDS, EDGE = ((20, 40), (40, 100), (100, 300)), 2.0              # Hz; how softly each band is cut out
SECONDS = np.arange(-15, 15)


def main(raw, event, gps, out, lowest="20,20,20"):
    ev, dets, low = M.load(raw, event, float(gps), "HLV", lowest)
    f, t, res = ev.frequencies, ev.times - ev.tcoarse, {}
    for k, d in enumerate(dets):
        for lo, hi in BANDS:
            band = np.clip((f - max(lo, low[k])) / EDGE, 0, 1) * np.clip((hi - f) / EDGE, 0, 1)
            x = np.fft.irfft(ev.strain[k] * ev.wht_filter[k] * band)
            energy = np.array([np.mean(x[(t >= a) & (t < a + 1)] ** 2) for a in SECONDS])
            energy /= energy[(SECONDS < -10) | (SECONDS >= 5)].mean()
            res[f"{d} {lo}-{hi} Hz"] = dict(zip(map(str, SECONDS.tolist()), energy.round(2).tolist()))
            print(d, f"{lo}-{hi} Hz", "| five seconds before the last one:", [round(float(e), 2) for e in energy[9:14]], "| last second: %.2f" % energy[14])
    json.dump({"event": event, "energy in the second that starts this long after the merger, over the calm stretch": res}, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
