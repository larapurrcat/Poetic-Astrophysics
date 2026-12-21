"""Download public LIGO/Virgo strain around each GWTC-6 (O4c) event from GWOSC.

Usage: python 02_fetch_strain.py params.csv cache_dir
Tries H1, L1, V1 for each event (64 s before to 32 s after the merger) with
gwpy's TimeSeries.fetch_open_data, retrying with backoff while GWOSC is down.
Writes cache_dir/<event>/<det>.hdf5 and skips files that already exist.
"""
import sys, os, time, csv
from gwpy.timeseries import TimeSeries

params, cache = sys.argv[1], sys.argv[2]
events = list(csv.DictReader(open(params)))

def fetch(det, gps):
    return TimeSeries.fetch_open_data(det, gps - 64, gps + 32, sample_rate=4096,
                                      cache=False, timeout=120)

for ev in events:
    name, gps = ev["event"], float(ev["gps_approx"])
    d = os.path.join(cache, name); os.makedirs(d, exist_ok=True)
    for det in ("H1", "L1", "V1"):
        out = os.path.join(d, f"{det}.hdf5"); miss = out + ".missing"
        if os.path.exists(out) or os.path.exists(miss):
            continue
        for attempt in range(12):
            try:
                ts = fetch(det, gps); ts.write(out, overwrite=True)
                print(name, det, "ok", flush=True); break
            except Exception as e:
                msg = str(e)
                # "no data" style answers mean the detector was off: record and move on
                if any(k in msg.lower() for k in ("cannot find", "no open data", "not found", "no data")):
                    open(miss, "w").write(msg[:500]); print(name, det, "none", flush=True); break
                wait = min(600, 15 * 2 ** attempt)
                print(name, det, "retry in", wait, "s:", msg[:120], flush=True)
                time.sleep(wait)
