"""Time-delay factor R_LU: how plausible the gap between two arrivals is for galaxy lensing vs unrelated events.

LVK's O4a release lists log10 R_LU per pair; it is a tight, smooth function of the time gap (r = -0.97).
We fit log10 R = c0 + c1 x + c2 x^2 with x = log10(gap in days) on those 3,570 values and reuse it.
LVK's O4a pairs only span gaps of 0 to ~220 days; for longer gaps (cross-run pairs, years apart) we
extrapolate linearly with the slope at 220 days. That extrapolation is a stated assumption, not LVK's model.

usage: python time_delay.py PO_final_results.csv superevent_map.csv OUT.json
"""
import datetime as dt, json, sys
import numpy as np, pandas as pd

def gap_days(e1, e2):
    t = lambda e: dt.datetime.strptime(e[2:], "%y%m%d_%H%M%S")
    return abs((t(e1) - t(e2)).total_seconds()) / 86400

def log10_R(days, fit):
    x = np.log10(np.maximum(days, 1e-3)); c = fit["coef"]; xm = fit["x_max"]
    inside = c[0] + c[1] * x + c[2] * x ** 2
    edge = c[0] + c[1] * xm + c[2] * xm ** 2; slope = c[1] + 2 * c[2] * xm
    return np.where(x <= xm, inside, edge + slope * (x - xm))

if __name__ == "__main__":
    po = pd.read_csv(sys.argv[1], index_col=0); sm = pd.read_csv(sys.argv[2]); s2e = dict(zip(sm.superevent, sm.event))
    po = po[po.event1.isin(s2e) & po.event2.isin(s2e)]
    d = np.array([gap_days(s2e[a], s2e[b]) for a, b in zip(po.event1, po.event2)])
    x = np.log10(np.maximum(d, 1e-3)); y = po.log10RLU.values
    c = np.polyfit(x, y, 2)[::-1]
    fit = dict(coef=list(map(float, c)), x_max=float(x.max()), n=int(len(x)))
    res = y - log10_R(d, fit)
    fit["rms_residual"] = float(np.sqrt(np.mean(res ** 2)))
    json.dump(fit, open(sys.argv[3], "w"), indent=1)
    print(fit)
    for days in (0.5, 5, 30, 100, 220, 365, 1000, 3000):
        print(days, round(float(log10_R(days, fit)), 2))
