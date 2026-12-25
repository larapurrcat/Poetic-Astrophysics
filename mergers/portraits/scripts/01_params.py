"""Build the parameter table for every GWTC-6 (O4c) event from the official
LVK PESummary table on Zenodo (record 24406113).

Usage: python 01_params.py path/to/IGWN-GWTC6p0-...-PESummaryTable.hdf5 out.csv

One row per event. Preferred analysis: 'Mixed' (combined) if present, else the
first available of SEOBNRv5PHM:Bilby, IMRPhenomXPHM-SpinTaylor:Bilby, then any.
Values are medians with 90% credible bounds (lower/upper offsets as in the table).
"""
import sys, csv, h5py, numpy as np
from datetime import datetime, timezone
from astropy.time import Time

PREF = ["Mixed:Bilby", "SEOBNRv5PHM:Bilby", "IMRPhenomXPHM-SpinTaylor:Bilby", "IMRPhenomXPNR:Bilby"]
COLS = ["mass_1_source", "mass_2_source", "total_mass_source", "chirp_mass_source",
        "final_mass_source", "chi_eff", "final_spin", "luminosity_distance",
        "redshift", "network_matched_filter_snr"]

def gps_from_name(name):
    d = datetime.strptime(name[2:], "%y%m%d_%H%M%S").replace(tzinfo=timezone.utc)
    return float(Time(d).gps)

rows = h5py.File(sys.argv[1], "r")["summary_info"][:]
by_ev = {}
for r in rows:
    by_ev.setdefault(r["gw_name"].decode(), []).append(r)

out = []
for ev in sorted(by_ev):
    rs = by_ev[ev]
    labels = [r["result_label"].decode() for r in rs]
    pick = None
    for p in PREF:
        for r, l in zip(rs, labels):
            if l.endswith("C00:" + p):
                pick = r; break
        if pick is not None: break
    if pick is None:
        pick = rs[0]
    rec = {"event": ev, "gps_approx": round(gps_from_name(ev), 1),
           "analysis": pick["result_label"].decode().split("C00:")[-1]}
    for c in COLS:
        for s in ("median", "lower", "upper"):
            k = f"{c}_{s}"
            v = float(pick[k])
            if (k + ".mask") in pick.dtype.names and pick[k + ".mask"]:
                v = float("nan")
            rec[k] = round(v, 4)
    out.append(rec)

with open(sys.argv[2], "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]))
    w.writeheader(); w.writerows(out)
print(len(out), "events ->", sys.argv[2])
