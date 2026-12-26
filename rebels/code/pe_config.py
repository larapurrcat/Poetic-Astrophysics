"""What did LVK's own analysis do to the data around each event?

Reads only the small configuration tables stored next to the posterior samples (HTTP range requests,
no multi-GB downloads) and prints, for every analysis of every event: which data channel each detector
used (glitch-subtracted channels carry it in their name), the low-frequency cut, and the segment length.
A raised low-frequency cut or a cleaned channel is LVK's footprint of a glitch near the signal.

Usage: python pe_config.py ZENODO_FILES_TSV OUT_JSON EVENT [EVENT ...]
"""
import json, sys
from concurrent.futures import ThreadPoolExecutor
import fsspec, h5py

KEEP = ("channel", "frame", "data-dict", "data_dict", "frequency", "duration", "glitch", "trigger",
        "detectors", "data-find", "data_find", "psd", "post_trigger", "post-trigger", "sampling", "waveform")


def text(v):
    v = v[()] if hasattr(v, "shape") else v
    if hasattr(v, "tolist"):
        v = v.tolist()
    while isinstance(v, list) and len(v) == 1:
        v = v[0]
    return v.decode() if isinstance(v, bytes) else str(v)


def walk(group, prefix=""):
    for key in group:
        item = group[key]
        if isinstance(item, h5py.Group):
            yield from walk(item, prefix + key + "/")
        else:
            yield prefix + key, item


def one(event, url):
    fs = fsspec.filesystem("https", block_size=2**18)
    res = {}
    with fs.open(url, "rb", cache_type="blockcache") as fh, h5py.File(fh, "r") as f:
        for label in f:
            if label in ("history", "version"):
                continue
            res[label] = {"_groups": sorted(f[label].keys())}
            for part in ("config_file", "meta_data"):
                if part not in f[label]:
                    continue
                for path, item in walk(f[label][part]):
                    if any(k in path.lower() for k in KEEP) and item.size <= 50:
                        res[label][part + "/" + path] = text(item)[:400]
    return res


def main():
    tsv, out, events = sys.argv[1], sys.argv[2], sys.argv[3:]
    rows = [l.split() for l in open(tsv)]
    urls = {ev: next(r[3] for r in rows if ev in r[1] and "combined_PEDataRelease" in r[1]) for ev in events}

    def job(ev):
        for attempt in range(3):
            try:
                return ev, one(ev, urls[ev])
            except Exception as e:
                err = f"{type(e).__name__}: {e}"
        return ev, {"error": err}

    with ThreadPoolExecutor(4) as ex:
        res = dict(ex.map(job, events))
    json.dump(res, open(out, "w"), indent=1)
    for ev in events:
        print("==", ev, {k: len(v) if isinstance(v, dict) else v for k, v in res[ev].items()}, flush=True)


if __name__ == "__main__":
    main()
