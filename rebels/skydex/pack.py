"""Put the Skydex entry together and check it against Skydex's limits. It does not submit anything.

Copies the entry, its two pictures, the scripts and the result files into OUT_DIR in the folder layout that Skydex
expects, then checks lengths and sizes and runs the entry's own "reproduce" command there.

Usage: python pack.py OUT_DIR        (OUT_DIR must not exist yet)
"""
import os, re, shutil, subprocess, sys
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
ENTRY = "rebels-wrong-way-black-holes"
CODE = ["scorecard.py", "census.py", "glitch_check.py", "mute_test.py", "crowd_odds.py", "mirror_universe.py",
        "list_zenodo_files.py", "fetch_samples.py", "fetch_strain.py", "pe_config.py", "lvk_gtwou.py", "sel_fit.py", "pdet_chi.py"]
RESULTS = ["scorecard.csv", "census.csv", "waveform_check.csv", "checks/crowd_odds.json", "checks/glitch_check.json",
           "checks/mute_test.json", "checks/mirror_universe.json", "checks/lvk_gtwou_summary.json"]


def main(out):
    os.makedirs(out)
    code, assets = (os.path.join(out, "findings", k, ENTRY) for k in ("code", "assets"))
    os.makedirs(code); os.makedirs(assets)
    shutil.copy(os.path.join(HERE, ENTRY + ".md"), os.path.join(out, "findings"))
    for f in ("cutout.webp", "figure.webp"):
        shutil.copy(os.path.join(HERE, "assets", f), assets)
    shutil.copy(os.path.join(HERE, "code_readme.md"), os.path.join(code, "README.md"))
    for f in CODE:
        shutil.copy(os.path.join(ROOT, "code", f), code)
    for f in RESULTS:
        shutil.copy(os.path.join(ROOT, "results", f), code)

    _, head, body = open(os.path.join(out, "findings", ENTRY + ".md"), encoding="utf8").read().split("---\n", 2)
    d = yaml.safe_load(head)
    words = len(re.findall(r"[^\s|]+", body))
    size = lambda p: os.path.getsize(os.path.join(out, p)) / 1024
    checks = [("short_description <= 120 characters", len(d["short_description"]), 120),
              ("figure_caption <= 140 characters", len(d["images"]["figure_caption"]), 140),
              ("body <= 500 words, table included", words, 500),
              ("cutout <= 150 KB", size(d["images"]["cutout"]), 150),
              ("figure <= 150 KB", size(d["images"]["figure"]), 150),
              ("largest code file <= 500 KB", max(size(os.path.join("findings/code", ENTRY, f)) for f in os.listdir(code)), 500)]
    ok = True
    for name, value, limit in checks:
        ok &= value <= limit
        print("ok  " if value <= limit else "FAIL", name, "->", round(value, 1))
    missing = [f["path"] for f in d["reproduce"]["files"] if not os.path.exists(os.path.join(out, f["path"]))]
    print("ok  " if not missing else "FAIL", "every listed file is there", missing or "")
    run = subprocess.run(d["reproduce"]["command"], shell=True, cwd=out, capture_output=True, text=True)
    made = os.path.join(out, "scorecard.csv")
    same = run.returncode == 0 and open(made).read() == open(os.path.join(code, "scorecard.csv")).read()
    print("ok  " if same else "FAIL", "the reproduce command rebuilds scorecard.csv", run.stderr[-300:])
    if os.path.exists(made):
        os.remove(made)
    shutil.rmtree(os.path.join(code, "__pycache__"), ignore_errors=True)
    sys.exit(0 if ok and not missing and same else 1)


if __name__ == "__main__":
    main(sys.argv[1])
