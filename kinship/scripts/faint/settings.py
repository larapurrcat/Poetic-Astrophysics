"""The reference frequency of LVK's analysis behind our samples of every target.

  python settings.py SAMPLES_DIR CATALOG_FILES.csv TARGETS.txt OUT.csv

The spin angles, the tilt and the phase in LVK's samples describe a merger at one moment: when its signal passes the
reference frequency. For most mergers this is 20 Hz, for heavy ones often less. With the wrong reference frequency the
same numbers give the waveform of another merger. The number is read from the headers of LVK's files on Zenodo.
"""

import argparse
import csv
import json
import multiprocessing as mp
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

import fsspec
import h5py
import numpy as np

from fetch_table import choose_key


def read(name, label, url):
    with fsspec.filesystem("https").open(url, "rb", block_size=128 * 1024, cache_type="readahead") as remote:
        f = h5py.File(remote, "r")
        label = label or choose_key(list(f))
        return name, label, float(np.ravel(f[label]["meta_data/meta_data/f_ref"][()])[0])


def one(job):
    for wait in (5, 20, 60, 0):
        try:
            return read(*job)
        except (OSError, fsspec.exceptions.FSTimeoutError) as e:
            error = e
            time.sleep(wait)
    raise error


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in "samples catalog targets out".split():
        p.add_argument(x)
    a = p.parse_args()
    with open(a.catalog) as f:
        urls = {r["event"]: r["url"] for r in csv.DictReader(f)}
    jobs = []
    for name in (x.strip() for x in open(a.targets)):
        if name:
            z = np.load(os.path.join(a.samples, name + ".npz"))
            jobs.append((name, json.loads(str(z["meta"]))["pe_label"] if "meta" in z.files else None, urls[name]))
    with mp.get_context("spawn").Pool(8) as pool, open(a.out, "w", newline="") as f:  # mostly waiting for the network
        w = csv.writer(f, lineterminator="\n")
        w.writerow("target analysis f_ref".split())
        for row in pool.imap(one, jobs):
            w.writerow(row)
            f.flush()
