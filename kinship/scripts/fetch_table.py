"""Fetch one analysis' posterior_samples table from a remote LVK PE HDF5 file with a single HTTP range
request (h5py reads only the file metadata remotely to find the table's byte offset), then keep a fixed
random subset of samples and the columns the kinship analysis uses. One .npz per event.

usage: python fetch_table.py catalog_files.csv OUTDIR [--events-file list.txt] [--catalogs GWTC-4.0,...]
       [--prefer XPHM] [--workers 3] [--nsamp 5000]
"""
import argparse, csv, json, os, subprocess, tempfile, time, zlib
import concurrent.futures as cf
import numpy as np, h5py, fsspec

COLS = ["mass_1", "mass_2", "chirp_mass", "mass_ratio", "total_mass",
        "mass_1_source", "mass_2_source", "chirp_mass_source", "total_mass_source", "final_mass_source",
        "a_1", "a_2", "cos_tilt_1", "cos_tilt_2", "tilt_1", "tilt_2", "phi_12", "phi_jl", "chi_eff", "chi_p",
        "final_spin", "ra", "dec", "theta_jn", "psi", "phase", "luminosity_distance", "redshift", "geocent_time",
        "network_matched_filter_snr", "network_optimal_snr", "lambda_1", "lambda_2", "log_likelihood", "log_prior"]

PREFER = ["IMRPhenomXPHM-SpinTaylor:Bilby", "IMRPhenomXPHM-SpinTaylor", "C01:IMRPhenomXPHM", "C00:IMRPhenomXPHM"]

def choose_key(keys):
    keys = [k for k in keys if k not in ("history", "version")]
    for p in PREFER:
        for k in keys:
            if k.endswith(p):
                return k
    for k in keys:
        if "IMRPhenomXPHM" in k and "multiband" not in k:
            return k
    for k in keys:
        if "Mixed" in k:
            return k
    return keys[0]

def curl_range(url, start, length, path):
    for attempt in range(5):
        r = subprocess.run(["curl", "-sfL", "--max-time", "1800", "-r", f"{start}-{start + length - 1}", "-o", path, url])
        if r.returncode == 0 and os.path.getsize(path) == length:
            return
        time.sleep(15 * (attempt + 1))
    raise RuntimeError(f"range download failed for {url}")

def one(row, outdir, nsamp, seed):
    out = os.path.join(outdir, row["event"] + ".npz")
    if os.path.exists(out):
        return row["event"], "cached"
    fs = fsspec.filesystem("https")
    with fs.open(row["url"], "rb", block_size=256 * 1024, cache_type="readahead") as fh:
        f = h5py.File(fh, "r")
        key = choose_key(list(f.keys()))
        ds = f[key]["posterior_samples"]
        dtype, shape = ds.dtype, ds.shape
        off = ds.id.get_offset()
        if off is None:  # chunked/compressed: fall back to a normal (slower) remote read
            arr = ds[:]
        else:
            arr = None
            size = ds.id.get_storage_size()
    if arr is None:
        with tempfile.NamedTemporaryFile(dir=outdir, suffix=".bin", delete=False) as t:
            tmp = t.name
        try:
            curl_range(row["url"], off, size, tmp)
            arr = np.fromfile(tmp, dtype=dtype).reshape(shape)
        finally:
            os.remove(tmp)
    n = len(arr)
    rng = np.random.default_rng(seed)
    idx = np.sort(rng.choice(n, nsamp, replace=False)) if n > nsamp else np.arange(n)
    data = {c: arr[c][idx].astype(np.float64 if c == "geocent_time" else np.float32) for c in COLS if c in dtype.names}
    meta = dict(event=row["event"], catalog=row["catalog"], run=row["run"], pe_label=key, n_total=int(n), file=row["file"])
    np.savez_compressed(out + ".tmp.npz", meta=json.dumps(meta), **data)
    os.replace(out + ".tmp.npz", out)
    return row["event"], f"{key} n={n}"

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("catalog"); ap.add_argument("outdir")
    ap.add_argument("--events-file"); ap.add_argument("--catalogs")
    ap.add_argument("--workers", type=int, default=3); ap.add_argument("--nsamp", type=int, default=5000)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    rows = list(csv.DictReader(open(a.catalog)))
    if a.catalogs:
        rows = [r for r in rows if r["catalog"] in a.catalogs.split(",")]
    if a.events_file:
        keep = set(open(a.events_file).read().split())
        rows = [r for r in rows if r["event"] in keep]
    with cf.ThreadPoolExecutor(a.workers) as ex:
        futs = {ex.submit(one, r, a.outdir, a.nsamp, zlib.crc32(r["event"].encode())): r for r in rows}
        for i, fu in enumerate(cf.as_completed(futs)):
            try:
                print(i + 1, len(rows), *fu.result(), flush=True)
            except Exception as e:
                print(i + 1, len(rows), futs[fu]["event"], "FAILED", type(e).__name__, e, flush=True)
