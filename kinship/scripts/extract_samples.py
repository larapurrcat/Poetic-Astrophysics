"""Read only the posterior-sample table we need from each remote LVK PE file (HTTP range reads),
keep a fixed random subset of samples and the columns used by the kinship analysis, save one .npz per event.

usage: python extract_samples.py catalog_files.csv OUTDIR [--workers 6] [--nsamp 5000]
"""
import argparse, csv, json, os, time, traceback
import concurrent.futures as cf
import numpy as np, h5py, fsspec

COLS = ["mass_1", "mass_2", "chirp_mass", "mass_ratio", "total_mass",
        "mass_1_source", "mass_2_source", "chirp_mass_source", "total_mass_source", "final_mass_source",
        "a_1", "a_2", "cos_tilt_1", "cos_tilt_2", "chi_eff", "chi_p", "final_spin",
        "ra", "dec", "theta_jn", "psi", "luminosity_distance", "redshift", "geocent_time",
        "network_matched_filter_snr", "network_optimal_snr", "lambda_1", "lambda_2", "log_likelihood"]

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

def one(row, outdir, nsamp, seed):
    out = os.path.join(outdir, row["event"] + ".npz")
    if os.path.exists(out):
        return row["event"], "cached"
    fs = fsspec.filesystem("https")
    for attempt in range(4):
        try:
            with fs.open(row["url"], "rb", block_size=4 * 2**20, cache_type="readahead") as fh:
                f = h5py.File(fh, "r")
                key = choose_key(list(f.keys()))
                ps = f[key]["posterior_samples"][:]
                n = len(ps)
                rng = np.random.default_rng(seed)
                idx = rng.choice(n, nsamp, replace=False) if n > nsamp else np.arange(n)
                data = {c: ps[c][idx].astype(np.float64 if c == "geocent_time" else np.float32)
                        for c in COLS if c in ps.dtype.names}
                meta = dict(event=row["event"], catalog=row["catalog"], key=key, n_total=int(n), file=row["file"])
                np.savez_compressed(out + ".tmp.npz", meta=json.dumps(meta), **data)
                os.replace(out + ".tmp.npz", out)
                return row["event"], f"{key} n={n}"
        except Exception as e:
            err = f"{type(e).__name__}: {e}"
            time.sleep(10 * (attempt + 1))
    return row["event"], "FAILED " + err

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("catalog"); ap.add_argument("outdir")
    ap.add_argument("--workers", type=int, default=6); ap.add_argument("--nsamp", type=int, default=5000)
    ap.add_argument("--only", default=None, help="comma list of catalogs")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    rows = list(csv.DictReader(open(a.catalog)))
    if a.only:
        rows = [r for r in rows if r["catalog"] in a.only.split(",")]
    with cf.ThreadPoolExecutor(a.workers) as ex:
        futs = [ex.submit(one, r, a.outdir, a.nsamp, 20261221 + i) for i, r in enumerate(rows)]
        for i, fu in enumerate(cf.as_completed(futs)):
            print(i + 1, len(rows), *fu.result(), flush=True)
