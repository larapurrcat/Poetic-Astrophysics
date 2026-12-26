"""List every file of the given Zenodo records (record, name, bytes, download link), as fetch_samples.py expects it.
Usage: python list_zenodo_files.py OUT.tsv 6513631 22685054 20275769 20348005 20348006 24406113"""
import json, subprocess, sys

with open(sys.argv[1], "w") as fh:
    for rec in sys.argv[2:]:
        page = subprocess.run(["curl", "-sfL", "--retry", "4", f"https://zenodo.org/api/records/{rec}"],
                              capture_output=True, check=True, timeout=300).stdout
        files = json.loads(page)["files"]
        for f in files:
            fh.write(f"{rec}\t{f['key']}\t{f['size']}\t{f['links']['self']}\n")
        print(rec, len(files), "files", flush=True)
