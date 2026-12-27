"""Fetch 96 s of public strain around every listed signal from GWOSC, resampled to 2048 Hz.

  python recordings.py LISTS.csv STRAIN_DIR          Hanford and Livingston, one file per signal
  python recordings.py LISTS.csv STRAIN_DIR --virgo  Virgo, in STRAIN_DIR/V1

GWOSC keeps 4096 s in one file of 130 MB. We read only the few pieces we need (about 1 MB per signal and detector). Files
that exist are skipped, so the script can be started again after a break.
"""

import argparse
import io
import multiprocessing as mp
import os
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")

import h5py
import numpy as np
import pandas as pd
import requests
from scipy.signal import resample_poly

BEFORE, AFTER, RATE, FILE = 72, 24, 4096, 4096  # seconds, seconds, samples per second, seconds per GWOSC file
BLOCK = 2**16
URL = "https://gwosc.org/archive/data/{run}_4KHZ_R1/{folder}/{site}-{det}_GWOSC_{run}_4KHZ_R1-{start}-4096.hdf5"
W = {}


class Remote(io.RawIOBase):
    """A file on a web server that h5py can read. Large reads run ahead by about as much as we will need."""

    def __init__(self, session, url, ahead):
        self.session, self.url, self.ahead, self.at, self.blocks = session, url, ahead, 0, {}
        r = self.get(0, BLOCK - 1)
        self.size, self.blocks[0] = int(r.headers["content-range"].split("/")[1]), r.content

    def get(self, first, last):
        for attempt in range(7):
            try:
                r = self.session.get(self.url, headers={"Range": f"bytes={first}-{last}"}, timeout=60)
                if r.status_code == 404:
                    raise FileNotFoundError(self.url)
                if r.status_code == 206:
                    return r
                problem = r.status_code
            except requests.RequestException as e:
                problem = repr(e)[:100]
            time.sleep(1.5 * 2**attempt)
        raise OSError(f"{problem} {self.url}")

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.at

    def seek(self, offset, whence=0):
        self.at = offset + (0, self.at, self.size)[whence]
        return self.at

    def readinto(self, buffer):
        n = min(len(buffer), self.size - self.at)
        if n <= 0:
            return 0
        i, j = self.at // BLOCK, (self.at + n - 1) // BLOCK
        missing = [k for k in range(i, j + 1) if k not in self.blocks]
        if missing:
            first, end = missing[0], j + 1
            if n > 8000:  # strain, not bookkeeping
                end = max(end, min(first + int(self.ahead * n / BLOCK) + 1, self.size // BLOCK + 1))
                self.ahead = max(self.ahead / 4, 4)
            data = self.get(first * BLOCK, min(end * BLOCK, self.size) - 1).content
            for k in range(first, end):
                self.blocks[k] = data[(k - first) * BLOCK : (k - first + 1) * BLOCK]
        whole = b"".join(self.blocks[k] for k in range(i, j + 1))
        buffer[:n] = whole[self.at - i * BLOCK :][:n]
        self.at += n
        return n


def read(session, run, det, start, end):
    """Strain between two GPS seconds; times without data are nan."""
    x = np.full((end - start) * RATE, np.nan)
    for t in range(start // FILE * FILE, end, FILE):
        lo, hi = max(start, t), min(end, t + FILE)
        url = URL.format(run=run, folder=t // 2**20 * 2**20, site=det[0], det=det, start=t)
        try:
            remote = Remote(session, url, (hi - lo) / 2 + 2)
        except FileNotFoundError:  # detector was off
            continue
        with h5py.File(remote, "r") as h:
            x[(lo - start) * RATE : (hi - start) * RATE] = h["strain/Strain"][(lo - t) * RATE : (hi - t) * RATE]
    return x


def fetch(job):
    run, name, gps = job
    session = W.setdefault("session", requests.Session())
    start, out = int(np.floor(gps)) - BEFORE, {}
    try:
        for det in W["detectors"]:
            x = read(session, run, det, start, start + BEFORE + AFTER)
            gap = ~np.isfinite(x)
            if gap.all():
                continue
            y = resample_poly(np.where(gap, 0, x), 1, 2, window=("kaiser", 8.0), padtype="line")
            y[gap[::2]] = np.nan
            out[det] = y.astype(np.float32)
    except Exception as e:
        return f"{name}: {e!r}"[:200]
    part = os.path.join(W["folder"], f"{name}.tmp.npz")
    np.savez(part, start=start, **out)
    os.replace(part, os.path.join(W["folder"], f"{name}.npz"))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("lists"), p.add_argument("strain"), p.add_argument("--virgo", action="store_true")
    p.add_argument("--procs", type=int, default=16, help="connections; every process holds one")
    a = p.parse_args()
    W.update(folder=os.path.join(a.strain, "V1") if a.virgo else a.strain, detectors=("V1",) if a.virgo else ("H1", "L1"))
    os.makedirs(W["folder"], exist_ok=True)
    t = pd.read_csv(a.lists, low_memory=False)
    jobs = [j for j in zip(t.run, t.name, t.gps) if not os.path.exists(os.path.join(W["folder"], f"{j[1]}.npz"))]
    with mp.get_context("fork").Pool(a.procs) as pool:
        for n, problem in enumerate(pool.imap_unordered(fetch, jobs), 1):
            if problem or n % 250 == 0:
                print(n, "of", len(jobs), problem or "", flush=True)
