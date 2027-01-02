"""Fetch posterior samples for every event in the LVK GWTC-6.0 population event list.

Reads only the needed posterior table from each public Zenodo HDF5 file over HTTP
range requests (no full multi-GB downloads), keeps a fixed set of columns, and
writes one compressed .npz per event.

Usage: python fetch_samples.py EVENTS_CSV ZENODO_FILES_TSV OUTDIR [N_WORKERS]
"""
import csv, sys, os, time, traceback, zlib
from concurrent.futures import ThreadPoolExecutor, as_completed
import subprocess
import numpy as np, h5py, fsspec

RECORDS = {"GWTC1": "6513631", "GWTC2p1": "6513631", "GWTC3": "22685054",
           "GWTC4p1": "20275769", "GWTC5": ("20348005", "20348006"), "GWTC6": "24406113"}
COLUMNS = ["mass_1", "mass_2", "mass_1_source", "mass_2_source", "chirp_mass", "chirp_mass_source",
           "mass_ratio", "total_mass_source", "chi_eff", "chi_p", "a_1", "a_2", "cos_tilt_1", "cos_tilt_2",
           "tilt_1", "tilt_2", "phi_12", "phi_jl", "spin_1z", "spin_2z", "luminosity_distance", "redshift",
           "ra", "dec", "theta_jn", "psi", "phase", "geocent_time", "log_likelihood", "log_prior",
           "network_matched_filter_snr", "network_optimal_snr", "final_mass_source", "final_spin",
           "chi_eff_infinity", "chi_p_infinity"]
MAX_SAMPLES = 20000
WHOLE_FILE = {"GWTC1", "GWTC2p1", "GWTC3"}

def find_url(files, event, catalog):
    recs = RECORDS[catalog]
    recs = recs if isinstance(recs, tuple) else (recs,)
    cands = [(k, u) for r, k, u in files if r in recs and event in k and k.endswith((".h5", ".hdf5"))
             and "nocosmo" not in k]
    pref = [c for c in cands if "mixed_cosmo" in c[0] or "combined_PEDataRelease" in c[0]]
    return (pref or cands)[0] if (pref or cands) else (None, None)

def read_table(ps, url):
    """Contiguous uncompressed tables are pulled with one ranged GET (fast);
    chunked or compressed ones fall back to h5py's own reader."""
    offset = ps.id.get_offset()
    if offset is None or ps.compression or ps.chunks:
        return ps[()]
    nbytes = ps.dtype.itemsize * ps.shape[0]
    # curl rather than requests: it is what works reliably through this network's proxy
    buf = subprocess.run(["curl", "-sfL", "--retry", "3", "-r", f"{offset}-{offset + nbytes - 1}", url],
                         capture_output=True, check=True, timeout=1800).stdout
    if len(buf) != nbytes:
        raise IOError(f"short read {len(buf)} of {nbytes}")
    return np.frombuffer(buf, dtype=ps.dtype)

def fetch(row, files, outdir):
    ev, label, cat = row["event_name"], row["pe_label"], row["catalog"]
    out = os.path.join(outdir, ev + ".npz")
    if os.path.exists(out):
        return ev, "cached"
    key, url = find_url(files, ev, cat)
    if url is None:
        return ev, "NO FILE"
    t = time.time()
    local = None
    if cat in WHOLE_FILE:
        # O1-O3 files are small but chunked and compressed, so ranged reads crawl: fetch them whole
        local = os.path.join(outdir, "_tmp_" + ev + ".h5")
        subprocess.run(["curl", "-sfL", "--retry", "3", "-o", local, url], check=True, timeout=3600)
    fs = fsspec.filesystem("https", block_size=2**20)
    with (open(local, "rb") if local else fs.open(url, "rb", cache_type="blockcache")) as fh, h5py.File(fh, "r") as f:
        labels = [k for k in f.keys() if k not in ("history", "version")]
        # GWTC-2.1/3 "mixed_cosmo" files drop the "_cosmo" suffix the population CSV uses
        use = next((l for l in (label, label.replace("_cosmo", "")) if l in f), None)
        if use is None:  # GWTC-6 labels carry a sampler suffix, e.g. "C00:SEOBNRv5PHM:Bilby"
            pre = [l for l in labels if l.startswith(label + ":")]
            use = next((l for l in pre if l.endswith(":Bilby")), pre[0] if pre else None)
        if use is None:
            return ev, f"NO LABEL {label} in {labels}"
        print(ev, "meta", round(time.time()-t), flush=True)
        ps = f[use]["posterior_samples"]
        data = ps[()] if local else read_table(ps, url)
        names = data.dtype.names
        rng = np.random.default_rng(zlib.crc32(ev.encode()))   # same thinning on every run
        idx = np.arange(len(data))
        if len(idx) > MAX_SAMPLES:
            idx = np.sort(rng.choice(idx, MAX_SAMPLES, replace=False))
        arrs = {c: np.asarray(data[c][idx], dtype=np.float64) for c in COLUMNS if c in names}
    if local:
        os.remove(local)
    np.savez_compressed(out, label=use, all_labels=np.array(labels), source_file=key, catalog=cat,
                        n_total=len(data), **arrs)
    return ev, f"ok {use} n={len(data)} cols={len(arrs)} {time.time()-t:.0f}s"

def main():
    events_csv, files_tsv, outdir = sys.argv[1:4]
    nw = int(sys.argv[4]) if len(sys.argv) > 4 else 6
    files = [(p[0], p[1], p[3]) for p in (l.split() for l in open(files_tsv))]
    rows = list(csv.DictReader(open(events_csv)))
    os.makedirs(outdir, exist_ok=True)
    def job(r):
        for attempt in range(3):
            try:
                return fetch(r, files, outdir)
            except Exception as e:
                err = f"ERR {type(e).__name__}: {e}"
                time.sleep(5 * (attempt + 1))
        return r["event_name"], err
    with ThreadPoolExecutor(nw) as ex:
        for fut in as_completed([ex.submit(job, r) for r in rows]):
            ev, msg = fut.result()
            print(ev, msg, flush=True)

if __name__ == "__main__":
    main()
