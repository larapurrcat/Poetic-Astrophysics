"""Our own list of mergers next to LVK's. Run it only after our list has been saved (SEARCH_RULES.md).

For the seconds we really searched: which of LVK's mergers and likely signals (p_astro of at least 0.5) did we hear, and does our
list hold anything that LVK's does not?

Usage: python compare.py OUT_DIR TRIGGERS.csv OUT.json
OUT_DIR: what scan.py and scan.py list wrote, with one log per block (GPS.log). TRIGGERS.csv: LVK's search lists put together by
kinship/scripts/faint/lists.py (published mergers have known=True).
"""
import csv, json, pathlib, re, sys

FIND, MAYBE, SAME = 0.01, 0.25, 0.5                                # false alarms per day; seconds between two times for the same signal
WINDOW, HOP, MERGER_AT = 128, 112, 15                              # as in scan.py


def searched(folder):
    """The merger times that the search covered, read from the logs."""
    out = []
    for f in sorted(pathlib.Path(folder).glob("[0-9]*.log")):
        for start, length in re.findall(r"^(\d+) \+ (\d+) s:", f.read_text(), re.M):
            start, length = int(start) + MERGER_AT, ((int(length) - WINDOW) // HOP + 1) * HOP
            out.append((start, start + length))
    return out


def number(x):
    return float(x) if x not in ("", "nan", "None") else float("nan")


def main(folder, triggers, out):
    times = searched(folder)
    ours = json.load(open(pathlib.Path(folder, "candidates.json")))
    kind = lambda x: "find" if x["per_day"] < FIND else "maybe" if x["per_day"] < MAYBE else "below our lines"
    lvk = [r for r in csv.DictReader(open(triggers)) if any(a <= float(r["gps"]) <= b for a, b in times)]
    print(f"{sum(b - a for a, b in times) / 86400:.2f} days searched. LVK's lists hold {sum(r['known'] == 'True' for r in lvk)} published mergers and {len(lvk)} signals of any kind there")
    res = {"days searched": round(sum(b - a for a, b in times) / 86400, 3), "LVK's mergers and likely signals": [], "ours that LVK's lists do not have": []}
    for r in sorted(lvk, key=lambda r: float(r["gps"])):
        if not (r["known"] == "True" or number(r["p_astro"]) >= 0.5):
            continue
        near = [x for x in ours if abs(x["gps"] - float(r["gps"])) < SAME]
        row = {"name": r["name"], "gps": round(float(r["gps"]), 2), "published merger": r["known"] == "True", "p_astro": round(number(r["p_astro"]), 3), "detectors": r["instruments"],
               "loudness, LVK": round(number(r["snr"]), 1), "Hanford": round(number(r["snr_H1"]), 1), "Livingston": round(number(r["snr_L1"]), 1),
               "ours": kind(near[0]) if near else "not heard", "clean loudness, ours": near[0]["clean"] if near else None, "false alarms per day, ours": near[0]["per_day"] if near else None}
        res["LVK's mergers and likely signals"].append(row)
        print(row)
    for x in ours:
        if kind(x) != "below our lines" and not any(abs(x["gps"] - float(r["gps"])) < SAME for r in lvk):
            res["ours that LVK's lists do not have"].append({"kind": kind(x), **x})
            print("only ours:", kind(x), x)
    json.dump(res, open(out, "w"), indent=1, allow_nan=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
