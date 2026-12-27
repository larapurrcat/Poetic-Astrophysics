"""One table of every signal in LVK's public search lists from O3a to O4c (fewer than 2 false alarms per day).

  python lists.py SAMPLES_DIR OUT.csv --o4 SearchSummaryTable.hdf5 ... --o3 search_data.tar.gz ...

O4 lists: the files "...SearchSummaryTable.hdf5" of Zenodo records 20276095 (O4a), 20348004 (O4b) and 24406545 (O4c).
O3 lists: the trigger files inside "search_data_GWTC2p1.tar.gz" (5759108, O3a) and "search_data.tar.gz" (5546665, O3b).

Columns: name, gps, false alarms per day of the most confident search, and the template of the most confident search that
uses templates (mf_*, m1, m2, s1z, s2z, snr_H1, ...). `known` marks the mergers with published parameters in SAMPLES_DIR,
`vetoed` the signals LVK rejected. O3 signals that are not known mergers are named T + date + time (UTC).
"""

import argparse
import csv
import datetime
import glob
import gzip
import os
import re
import tarfile

import numpy as np
import pandas as pd

COLUMNS = """run name gps far_per_day p_astro snr mchirp pipeline pipelines instruments vetoed known
    mf_pipe mf_far m1 m2 s1z s2z mf_mchirp mf_snr snr_H1 snr_L1 snr_V1""".split()
RUNS = {"GWTC4p1": "O4a", "GWTC5p0": "O4b", "GWTC6p0": "O4c"}
O3B_FROM = 1.254e9  # between the two halves of O3
LEAP_SECONDS = 18
NO_RATE = 9.0  # Hz; trigger files without a false alarm rate (kept, but never the most confident ones)


def text(x):
    return x.decode() if isinstance(x, bytes) else x


def chirp_mass(m1, m2):
    return (m1 * m2) ** 0.6 / (m1 + m2) ** 0.2


# ---------------------------------------------------------------- O4: one HDF5 table per run


def read_o4(path, known):
    import h5py

    with h5py.File(path) as h:
        t = {k: h[k][:] for k in h}
    run = RUNS[os.path.basename(path).split("-")[1]]
    best = {}
    for pipe in ("gstlal", "MBTA", "pycbc"):
        for r in t[pipe]:
            name = text(r["gw_name"])
            if name not in best or r["combined_far"] < best[name][1]:
                keys = "mass1 mass2 spin1z spin2z mchirp snr snr_H1 snr_L1 snr_V1".split()
                best[name] = (pipe, float(r["combined_far"]), *(float(r[k]) for k in keys))
    rows = []
    for r in t["search_summary"]:
        name = text(r["gw_name"])
        rows.append((
            run, name, float(r["gps_time"]), float(r["far"]) * 86400, 1 - float(r["p_Terrestrial"]), float(r["snr"]),
            float(r["mchirp"]), text(r["pipeline"]), text(r["pipelines"]), text(r["instruments"]),
            text(r["dq_status"]) == "DQ_veto", name in known, *best.get(name, ("",) + (np.nan,) * 10),
        ))  # fmt: skip
    return pd.DataFrame(rows, columns=COLUMNS)


# ---------------------------------------------------------------- O3: one small file per search and signal


def xml_table(doc, name):
    """Rows of one table of a LIGO_LW file."""
    m = re.search(rf'<Table Name="[^"]*{name}(?::table)?">(.*?)</Table>', doc, re.S)
    s = m and re.search(r"<Stream[^>]*>(.*?)</Stream>", m.group(1), re.S)
    if not s:
        return []
    keys = [c.split(":")[-1] for c in re.findall(r'<Column [^>]*?Name="([^"]+)"', m.group(1))]
    values = next(csv.reader([re.sub(r"\s*\n\s*", "", s.group(1).strip())], skipinitialspace=True), [])
    return [dict(zip(keys, values[i : i + len(keys)])) for i in range(0, len(values) - len(keys) + 1, len(keys))]


def read_xml(data, search):
    doc = data.decode("utf8", "replace")
    whole, single = xml_table(doc, "coinc_inspiral"), xml_table(doc, "sngl_inspiral")
    if not whole or not single:
        return None
    c, s = whole[0], single[0]
    row = dict(
        search=search, gps=int(c["end_time"]) + int(c["end_time_ns"]) * 1e-9, far=float(c["combined_far"]), snr=float(c["snr"]),
        m1=float(s["mass1"]), m2=float(s["mass2"]), s1z=float(s.get("spin1z") or 0), s2z=float(s.get("spin2z") or 0),
    )  # fmt: skip
    return row | {"snr_" + v["ifo"].strip('"'): float(v["snr"]) for v in single}


def read_cwb(data, search):
    d = dict(line.split(":", 1) for line in data.decode("utf8", "replace").splitlines() if ":" in line)
    if "time" not in d:
        return None
    return dict(
        search=search if search.startswith("cwb") else "cwb_" + search, gps=float(np.mean([float(v) for v in d["time"].split()])),
        snr=np.sqrt(float(d.get("likelihood", "nan"))), chirp=float(d["chirp"].split()[1]) if "chirp" in d else np.nan,
    )  # fmt: skip


def read_o3(path):
    rows = {}
    with tarfile.open(path, "r|gz") as tar:
        for f in tar:
            search, file = f.name.split("/")[-2:] if "/" in f.name else ("", f.name)
            if not f.isfile() or "skymap" in f.name:
                continue
            if file.endswith((".xml", ".xml.gz")):
                data = tar.extractfile(f).read()
                rows.setdefault((search, file), read_xml(gzip.decompress(data) if file.endswith(".gz") else data, search))
            elif file.endswith(".txt") and "cwb" in f.name.lower() and "psd" not in f.name.lower():
                rows.setdefault((search, file), read_cwb(tar.extractfile(f).read(), search))
    return [r for r in rows.values() if r]


def merge_o3(rows, known):
    """Triggers of different searches within one second are the same signal."""
    raw = pd.DataFrame(rows).sort_values("gps").reset_index(drop=True)
    raw["far"] = raw.far.fillna(NO_RATE)
    names, times = np.array(list(known)), np.array(list(known.values()))
    out = []
    for _, g in raw.groupby((raw.gps.diff().fillna(9) > 1.0).cumsum()):
        templates = g[~g.search.str.startswith("cwb")]
        b = templates.loc[templates.far.idxmin()] if len(templates) else None
        gps = float(g.gps.iloc[0] if b is None else b.gps)
        i = int(np.argmin(np.abs(times - gps)))
        found = abs(times[i] - gps) < 1
        utc = datetime.datetime(1980, 1, 6) + datetime.timedelta(seconds=gps - LEAP_SECONDS)
        if b is None:
            chirp, snr, best = float(g.chirp.iloc[0]), float(g.snr.iloc[0]), ("",) + (np.nan,) * 10
        else:
            chirp, snr = chirp_mass(b.m1, b.m2), b.snr
            best = b.search, b.far, b.m1, b.m2, b.s1z, b.s2z, chirp, b.snr, b.snr_H1, b.snr_L1, b.snr_V1
        out.append((
            "O3b" if gps > O3B_FROM else "O3a", names[i] if found else f"T{utc:%y%m%d_%H%M%S}", gps, g.far.min() * 86400, np.nan,
            snr, chirp, g.search.iloc[0], ",".join(sorted(set(g.search))), "", False, bool(found), *best,
        ))  # fmt: skip
    return pd.DataFrame(out, columns=COLUMNS).drop_duplicates("name")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("samples"), p.add_argument("out")
    p.add_argument("--o4", nargs="*", default=[]), p.add_argument("--o3", nargs="*", default=[])
    a = p.parse_args()
    known = {}
    for path in glob.glob(os.path.join(a.samples, "GW*.npz")):
        with np.load(path) as z:
            known[os.path.basename(path)[:-4]] = float(np.median(z["geocent_time"]))
    parts = [read_o4(x, known) for x in a.o4]
    if a.o3:
        parts.append(merge_o3([r for x in a.o3 for r in read_o3(x)], known))
    t = pd.concat(parts).sort_values("gps").reset_index(drop=True)
    t.to_csv(a.out, index=False)
    print(t.groupby("run").agg(signals=("name", "size"), known=("known", "sum"), vetoed=("vetoed", "sum")))
