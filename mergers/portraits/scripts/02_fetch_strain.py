"""Download public LIGO/Virgo strain around each GWTC-6 (O4c) event from GWOSC.

Usage: python 02_fetch_strain.py params.csv gwosc_events.json cache_dir [shard nshards]
(Optional shard/nshards split the events so several copies can run in parallel.)
For each event, downloads the detectors used in the LVK analysis (64 s before
to 32 s after the GWOSC merger time) with
gwpy's TimeSeries.fetch_open_data, retrying with backoff while GWOSC is down.
Writes cache_dir/<event>/<det>.hdf5 and skips files that already exist.
"""
import sys, os, time, csv, json
from gwpy.timeseries import TimeSeries

params, evfile, cache = sys.argv[1:4]
info = json.load(open(evfile))
shard, nshards = (int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else (0, 1)
events = list(csv.DictReader(open(params)))
events = events[shard::nshards]

def fetch(det, gps):
    return TimeSeries.fetch_open_data(det, gps - 64, gps + 32, sample_rate=4096,
                                      cache=False, timeout=120)

for ev in events:
    name = ev["event"]; gps = info[name]["gps"]
    d = os.path.join(cache, name); os.makedirs(d, exist_ok=True)
    for det in info[name]["detectors"]:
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
