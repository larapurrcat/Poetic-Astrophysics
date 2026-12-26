"""List every GWTC-6.0 event on GWOSC with its exact GPS time and the detectors
used in the LVK analysis. Usage: python 00_gwosc_events.py out.json
(101 events: 68 with full parameter estimation + 33 lower-significance candidates.)
"""
import sys, json, time, urllib.request

url = "https://gwosc.org/api/v2/event-versions?release=GWTC-6.0"
events = {}
while url:
    for attempt in range(8):
        try:
            d = json.load(urllib.request.urlopen(url, timeout=90)); break
        except Exception as e:
            print("retry", attempt, e); time.sleep(min(300, 10 * 2 ** attempt))
    for r in d["results"]:
        events[r["name"]] = {"gps": r["gps"], "detectors": r["detectors"],
                             "version": r["version"], "doi": r.get("doi")}
    url = d["next"]
json.dump(dict(sorted(events.items())), open(sys.argv[1], "w"), indent=1)
print(len(events), "events")
