"""For chunked/compressed PE files (GWTC-2.1, GWTC-3) ranged reads crawl: download the whole file,
extract the table like fetch_table.py, delete the file. usage: python fetch_whole.py catalog_files.csv OUTDIR events.txt TMPDIR"""
import csv, json, os, subprocess, sys, zlib
import numpy as np, h5py
sys.path.insert(0, os.path.dirname(__file__))
from fetch_table import COLS, choose_key

cat, outdir, evfile, tmpdir = sys.argv[1:5]
keep = set(open(evfile).read().split())
os.makedirs(outdir, exist_ok=True); os.makedirs(tmpdir, exist_ok=True)
for row in csv.DictReader(open(cat)):
    if row["event"] not in keep or os.path.exists(os.path.join(outdir, row["event"] + ".npz")):
        continue
    tmp = os.path.join(tmpdir, row["event"] + ".h5")
    for attempt in range(4):
        if subprocess.run(["curl", "-sfL", "--max-time", "3600", "-o", tmp, row["url"]]).returncode == 0:
            break
    try:
        with h5py.File(tmp, "r") as f:
            key = choose_key(list(f.keys())); arr = f[key]["posterior_samples"][:]
        n = len(arr); rng = np.random.default_rng(zlib.crc32(row["event"].encode()))
        idx = np.sort(rng.choice(n, 5000, replace=False)) if n > 5000 else np.arange(n)
        data = {c: arr[c][idx].astype(np.float64 if c == "geocent_time" else np.float32) for c in COLS if c in arr.dtype.names}
        meta = dict(event=row["event"], catalog=row["catalog"], run=row["run"], pe_label=key, n_total=int(n), file=row["file"])
        np.savez_compressed(os.path.join(outdir, row["event"] + ".npz"), meta=json.dumps(meta), **data)
        print(row["event"], key, n, flush=True)
    except Exception as e:
        print(row["event"], "FAILED", e, flush=True)
    finally:
        if os.path.exists(tmp): os.remove(tmp)
