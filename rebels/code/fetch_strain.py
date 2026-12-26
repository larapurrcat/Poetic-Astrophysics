"""Fetch public GWOSC 4 kHz strain (-64 s to +32 s) around each event for each detector.
Usage: python fetch_strain.py OUTDIR EVENT:GPS [EVENT:GPS ...]"""
import os, sys
from gwpy.timeseries import TimeSeries

out = sys.argv[1]
for arg in sys.argv[2:]:
    ev, gps = arg.split(":"); gps = float(gps)
    os.makedirs(os.path.join(out, ev), exist_ok=True)
    for det in ("H1", "L1", "V1"):
        fn = os.path.join(out, ev, f"{det}.hdf5")
        if os.path.exists(fn):
            continue
        try:
            ts = TimeSeries.fetch_open_data(det, gps - 64, gps + 32, sample_rate=4096, verbose=False, timeout=120)
            ts.name = f"{det}:GWOSC-4KHZ_R1_STRAIN"
            ts.write(fn, path=ts.name)
            print(ev, det, "ok", flush=True)
        except Exception as e:
            print(ev, det, "unavailable:", type(e).__name__, str(e)[:120], flush=True)
