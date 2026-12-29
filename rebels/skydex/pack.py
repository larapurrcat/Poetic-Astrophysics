"""Put the Skydex entry together and check it against Skydex's limits. It does not submit anything.

Copies the entry, its pictures, the scripts and the small result files into OUT_DIR in the folder layout that Skydex
expects, then checks lengths and sizes, runs the entry's own "reproduce" command there, and saves what it prints as
what_you_should_see.txt.

Usage: python pack.py OUT_DIR        (OUT_DIR must not exist yet)
"""
import os, re, shutil, subprocess, sys
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
ENTRY = "rebels-wrong-way-black-holes"
CODE = ["check.py", "make_small.py",                                                            # every number in the entry
        "measure.py", "rounds.py", "fair.py", "practice.py", "reference_note.py",               # spins from raw recordings
        "wave_wall.py", "false_alarm_test.py", "one_at_a_time.py", "oval_test.py",              # attacks on GW241110
        "out_of_tune.py", "noise_near.py", "quick_table.py", "split_waves.c", "distances.py", "pool.py", "second_look.py",
        "bells.py", "corner.py", "walk.py", "lvk_samples.py", "darts.py",                       # the merger with a second story
        "shortcut_check.py", "two_stories.py", "window_edge.py", "long_way.py", "tail_check.py", "reference_flip.py",    # is the measuring program right?
        "fetch_samples.py", "fetch_strain.py", "list_zenodo_files.py", "pe_config.py",          # public data
        "census.py", "glitch_check.py", "mute_test.py", "crowd_odds.py", "scorecard.py",        # the seven
        "lvk_gtwou.py", "pdet_chi.py", "sel_fit.py", "mirror_universe.py", "crowd_test.py", "bet.py",      # the crowd
        "faint/pick.py", "faint/plant.py", "faint/recordings.py", "faint/judge.py"]             # the half-heard signals


def main(out):
    os.makedirs(out)
    code, assets = (os.path.join(out, "findings", k, ENTRY) for k in ("code", "assets"))
    os.makedirs(code); os.makedirs(assets)
    shutil.copy(os.path.join(HERE, ENTRY + ".md"), os.path.join(out, "findings"))
    for f in os.listdir(os.path.join(HERE, "assets")):
        shutil.copy(os.path.join(HERE, "assets", f), assets)
    shutil.copy(os.path.join(HERE, "code_readme.md"), os.path.join(code, "README.md"))
    for f in CODE:
        shutil.copy(os.path.join(ROOT, "code", f), code)
    for f in ("RULES.md", "FAINT_RULES.md"):
        shutil.copy(os.path.join(ROOT, f), code)
    small = os.path.join(ROOT, "results", "small")
    for f in os.listdir(small):
        shutil.copy(os.path.join(small, f), code)

    _, head, body = open(os.path.join(out, "findings", ENTRY + ".md"), encoding="utf8").read().split("---\n", 2)
    d = yaml.safe_load(head)
    run = subprocess.run(d["reproduce"]["command"], shell=True, cwd=out, capture_output=True, text=True)
    with open(os.path.join(code, "what_you_should_see.txt"), "w", encoding="utf8") as fh:
        fh.write(run.stdout)
    shutil.rmtree(os.path.join(code, "__pycache__"), ignore_errors=True)

    words = len(re.findall(r"[^\s|]+", re.sub(r"!\[[^\]]*\]\([^)]*\)", "", body)))
    size = lambda p: os.path.getsize(os.path.join(out, p)) / 1024
    im = d["images"]
    pictures = {im["cutout"], im["figure"], *(c["src"] for c in im["cutouts"]), *re.findall(r"!\[[^\]]*\]\(([^)]+)\)", body)}
    checks = [("short_description <= 120 characters", len(d["short_description"]), 120),
              ("figure_caption <= 140 characters", len(im["figure_caption"]), 140),
              ("body <= 500 words, table included", words, 500),
              ("largest picture <= 150 KB", max(map(size, pictures)), 150),
              ("largest code file <= 500 KB", max(size(os.path.join("findings/code", ENTRY, f)) for f in os.listdir(code)), 500),
              ("files <= 100", sum(len(f) for _, _, f in os.walk(out)), 100)]
    ok = True
    for name, value, limit in checks:
        ok &= value <= limit
        print("ok  " if value <= limit else "FAIL", name, "->", round(value, 1))
    missing = [f["path"] for f in d["reproduce"]["files"] if not os.path.exists(os.path.join(out, f["path"]))]
    missing += [f for f in os.listdir(assets) if os.path.join("findings/assets", ENTRY, f) not in pictures]
    print("ok  " if not missing else "FAIL", "every listed file is there, and every picture is listed", missing or "")
    print("ok  " if run.returncode == 0 else "FAIL", "the reproduce command runs", run.stderr[-300:])
    print(run.stdout)
    sys.exit(0 if ok and not missing and run.returncode == 0 else 1)


if __name__ == "__main__":
    main(sys.argv[1])
