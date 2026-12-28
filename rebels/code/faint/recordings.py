"""Fetch 1024 s of public strain (4096 Hz) around every signal of a list, in the format measure.py reads. If the detector
was off for a part of it, we keep the unbroken stretch that holds the signal, and drop the detector if that is too short.

Usage: python recordings.py SIGNALS.csv RAW_DIR [CONNECTIONS]
GWOSC keeps 4096 s in one file of 130 MB. We read only the part we need, about 30 MB per signal and detector (the class
Remote is from kinship/scripts/faint/recordings.py). Files that exist are skipped. Needs gwpy, h5py and requests.
"""
import csv, io, multiprocessing as mp, os, sys, time

os.environ.setdefault("OMP_NUM_THREADS", "1")
import gwpy.timeseries, h5py, numpy as np, requests

HALF, RATE, FILE, BLOCK = 512, 4096, 4096, 2**16
BEFORE, AFTER, SHORTEST = 33, 9, 120                       # seconds we need before and after the merger, and in all. Below 17 s after it, measure.py needs --filter 16
URL = "https://gwosc.org/archive/data/{run}_4KHZ_R1/{folder}/{site}-{det}_GWOSC_{run}_4KHZ_R1-{start}-4096.hdf5"


class Remote(io.RawIOBase):
    """A file on a web server that h5py can read. Large reads run ahead by about as much as we will need."""

    def __init__(self, session, url, ahead):
        self.session, self.url, self.ahead, self.at, self.blocks = session, url, ahead, 0, {}
        r = self.get(0, BLOCK - 1)
        self.size, self.blocks[0] = int(r.headers["content-range"].split("/")[1]), r.content

    def get(self, first, last):
        problem = ""
        for attempt in range(7):
            try:
                r = self.session.get(self.url, headers={"Range": f"bytes={first}-{last}"}, timeout=90)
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
            if n > 8000:                                   # strain, not bookkeeping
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
        try:
            remote = Remote(session, URL.format(run=run, folder=t // 2**20 * 2**20, site=det[0], det=det, start=t), min((hi - lo) / 2 + 2, 200))
        except FileNotFoundError:                          # the detector was off
            continue
        with h5py.File(remote, "r") as h:
            x[(lo - start) * RATE : (hi - start) * RATE] = h["strain/Strain"][(lo - t) * RATE : (hi - t) * RATE]
    return x


def fetch(job):
    run, name, gps, det, path = job
    start = int(gps) - HALF
    try:
        x = read(requests.Session(), run, det, start, start + 2 * HALF)
    except Exception as e:
        return f"{name} {det}: {e!r}"[:200]
    now, bad = int((gps - start) * RATE), np.flatnonzero(~np.isfinite(x))
    a, b = bad[bad <= now].max(initial=-1) + 1, bad[bad >= now].min(initial=len(x))
    if now - a < BEFORE * RATE or b - now < AFTER * RATE or b - a < SHORTEST * RATE:
        open(path + ".off", "w").close()
        return f"{name} {det}: off"
    gwpy.timeseries.TimeSeries(x[a:b], t0=start + a / RATE, sample_rate=RATE, name=det).write(path + ".tmp.hdf5", format="hdf5", path="strain", overwrite=True)
    os.replace(path + ".tmp.hdf5", path)
    return f"{name} {det}: ok"


if __name__ == "__main__":
    jobs = []
    for r in csv.DictReader(open(sys.argv[1])):
        folder = os.path.join(sys.argv[2], r["name"])
        os.makedirs(folder, exist_ok=True)
        for det in ("H1", "L1", "V1"):
            path = os.path.join(folder, f"{det[0]}_{r['name']}.hdf5")
            if not os.path.exists(path) and not os.path.exists(path + ".off"):
                jobs.append((r["run"], r["name"], float(r["gps"]), det, path))
    with mp.get_context("fork").Pool(int(sys.argv[3]) if len(sys.argv) > 3 else 6) as pool:
        for n, line in enumerate(pool.imap_unordered(fetch, jobs), 1):
            print(n, "of", len(jobs), line, flush=True)
