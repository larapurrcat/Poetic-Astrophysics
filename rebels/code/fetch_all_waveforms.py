"""For a short list of candidate events, pull chi_eff (and a few columns) from EVERY waveform
analysis in the event's PE file, to check that the wrong-way verdict does not depend on the model.

Usage: python fetch_all_waveforms.py EVENTS_CSV ZENODO_FILES_TSV OUTDIR [N_WORKERS]
EVENTS_CSV needs event_name and catalog columns.
"""
import csv, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np, h5py, fsspec
from fetch_samples import find_url, read_table, WHOLE_FILE

COLS = ["chi_eff", "chi_p", "mass_1_source", "mass_2_source", "mass_ratio", "cos_tilt_1", "cos_tilt_2", "a_1", "a_2"]


def one(row, files, outdir):
    ev, cat = row["event_name"], row["catalog"]
    out = os.path.join(outdir, ev + "_allwf.npz")
    if os.path.exists(out):
        return ev, "cached"
    key, url = find_url(files, ev, cat)
    local = None
    if cat in WHOLE_FILE:
        local = os.path.join(outdir, "_tmp_" + ev + ".h5")
        subprocess.run(["curl", "-sfL", "--retry", "3", "-o", local, url], check=True, timeout=3600)
    fs = fsspec.filesystem("https", block_size=2**20)
    res = {}
    with (open(local, "rb") if local else fs.open(url, "rb", cache_type="blockcache")) as fh, h5py.File(fh, "r") as f:
        for lab in f.keys():
            if lab in ("history", "version") or "posterior_samples" not in f[lab]:
                continue
            ps = f[lab]["posterior_samples"]
            try:
                data = ps[()] if local else read_table(ps, url)
            except Exception as e:
                res[lab + "|error"] = np.array([str(e)])
                continue
            for c in COLS:
                if c in data.dtype.names:
                    res[f"{lab}|{c}"] = np.asarray(data[c], dtype=np.float32)
    if local:
        os.remove(local)
    np.savez_compressed(out, **res)
    labs = sorted({k.split("|")[0] for k in res})
    return ev, f"ok {len(labs)} analyses: {labs}"


def main():
    ev_csv, files_tsv, outdir = sys.argv[1:4]
    nw = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    files = [(p[0], p[1], p[3]) for p in (l.split() for l in open(files_tsv))]
    rows = list(csv.DictReader(open(ev_csv)))
    os.makedirs(outdir, exist_ok=True)

    def job(r):
        err = None
        for a in range(3):
            try:
                return one(r, files, outdir)
            except Exception as e:
                err = f"ERR {type(e).__name__}: {e}"
                time.sleep(5 * (a + 1))
        return r["event_name"], err

    with ThreadPoolExecutor(nw) as ex:
        for fut in as_completed([ex.submit(job, r) for r in rows]):
            print(*fut.result(), flush=True)


if __name__ == "__main__":
    main()
