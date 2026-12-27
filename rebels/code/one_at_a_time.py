"""Does one detector, or one band of notes, carry the whole story of GW241110?

A lesson from GW191109, another merger that seemed to spin backwards: much of that came from one noisy band in one
detector (arXiv 2409.03912). So we ask GW241110 again with Hanford alone, with Livingston alone, and with one band of
notes muted at a time, on the yardstick of wave_wall.py. The rule was fixed beforehand (RULES.md): no single detector and
no single band may turn the answer around, meaning below 50% backwards.

Usage: python one_at_a_time.py RAW_DIR OUT.json [MUTE]      MUTE is "none" or a band like "20,40"; without it, all in turn
"""
import json, sys
from wave_wall import F, Recording, Wall, pairs_like          # before numpy: it limits numpy to one core
import numpy as np

EVENT, GPS, LOWEST = "GW241110_124123", 1415277701.6666, {"H": 20, "L": 30}
REF = dict(mchirp=11.35, q=0.5, s1z=-0.3, s2z=-0.3)           # any wave close to the best fit will do
BANDS = {"none": None, "20,40": (20, 40), "40,80": (40, 80), "80,160": (80, 160), "160,2000": (160, 2000)}
WIDTH, STEPS = 0.45, 37


def ask(raw, mute):
    rec = Recording(raw, EVENT, "HL", LOWEST, muted=BANDS[mute])
    wall = Wall(rec, *pairs_like(rec, REF, 10.5, np.random.default_rng(3), n=4000, width=WIDTH, steps=STEPS))
    cut, out = rec.cut(GPS), {}
    for dets, name in ((None, "both"), ("H", "Hanford alone"), ("L", "Livingston alone"))[:3 if mute == "none" else 1]:
        lnl = wall.fit(cut, detectors=dets)
        size = wall.size.sum(0) if dets is None else wall.size["HL".index(dets)]
        w = wall.prior * size ** 1.5 * np.exp(lnl - lnl.max())
        rim = np.isin(np.arange(len(lnl)) % STEPS, (0, STEPS - 1))
        a = wall.answer(lnl)
        a["share at the rim of the wall"] = float(w[rim].sum() / w.sum())          # should be close to nothing
        out[name if mute == "none" else f"without {mute.replace(',', ' to ')} Hz"] = {k: np.round(v, 4).tolist() for k, v in a.items()}
    print(mute, len(wall.q), "waves,", wall.rank, "building blocks", json.dumps(out), flush=True)
    return out


if __name__ == "__main__":
    raw, out, which = sys.argv[1], sys.argv[2], sys.argv[3:] or list(BANDS)
    json.dump({k: v for m in which for k, v in ask(raw, m).items()}, open(out, "w"), indent=1)
