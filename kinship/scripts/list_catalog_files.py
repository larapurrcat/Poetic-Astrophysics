"""Build data/catalog_files.csv: one row per event PE file across all GWTC releases on Zenodo."""
import csv, json, re, sys, urllib.request

RELEASES = [  # (catalog label, zenodo record, observing run, file-name filter)
    ("GWTC-2.1", 6513631, "O3a", "_mixed_cosmo.h5"),
    ("GWTC-3", 8177023, "O3b", "_mixed_cosmo.h5"),
    ("GWTC-4.0", 17602505, "O4a", "PEDataRelease.hdf5"),
    ("GWTC-5.0", 20348005, "O4b", "PEDataRelease.hdf5"),
    ("GWTC-5.0", 20348006, "O4b", "PEDataRelease.hdf5"),
    ("GWTC-6.0", 24406113, "O4c", "PEDataRelease.hdf5"),
]

def main(out):
    rows = []
    for cat, rec, run, filt in RELEASES:
        d = json.load(urllib.request.urlopen(f"https://zenodo.org/api/records/{rec}"))
        for f in d["files"]:
            if not f["key"].endswith(filt):
                continue
            m = re.search(r"(GW\d{6}_\d{6})", f["key"])
            rows.append(dict(event=m.group(1), catalog=cat, run=run, record=rec, file=f["key"], size_mb=round(f["size"] / 1e6, 1),
                             url=f"https://zenodo.org/api/records/{rec}/files/{f['key']}/content"))
    rows.sort(key=lambda r: r["event"])
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    print(len(rows), "files,", len({r['event'] for r in rows}), "unique events")

if __name__ == "__main__":
    main(sys.argv[1])
