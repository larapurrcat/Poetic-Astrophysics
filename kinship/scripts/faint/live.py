"""When were one, two or three detectors recording? (GWOSC timelines)

  python live.py LISTS.csv OUT.csv      from the first to the last listed signal of every observing run
"""

import sys

import numpy as np
import pandas as pd
import requests

URL = "https://gwosc.org/timeline/segments/json/{run}_4KHZ_R1/{det}_DATA/{start}/{length}/"


def spans(run, start, end):
    """(start, end, number of detectors) for every stretch of time in which that number stays the same."""
    steps = [(start, 0), (end, 0)]
    for det in ("H1", "L1", "V1"):
        r = requests.get(URL.format(run=run, det=det, start=start, length=end - start), timeout=120)
        if r.status_code == 404:  # not in this release
            continue
        r.raise_for_status()
        for a, b in r.json()["segments"]:
            steps += [(max(a, start), 1), (min(b, end), -1)]
    t, change = np.array(sorted(steps)).T
    on = np.cumsum(change)
    return [(run, a, b, n) for a, b, n in zip(t[:-1], t[1:], on[:-1]) if b > a]


if __name__ == "__main__":
    lists = pd.read_csv(sys.argv[1], low_memory=False)
    rows = [x for run, g in lists.groupby("run") for x in spans(run, int(g.gps.min()), int(g.gps.max()) + 1)]
    r = pd.DataFrame(rows, columns=["run", "start", "end", "detectors"])
    r.to_csv(sys.argv[2], index=False)
    r["days"] = (r.end - r.start) / 86400
    print(r.pivot_table(index="run", columns="detectors", values="days", aggfunc="sum").round(1))
