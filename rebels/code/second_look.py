"""The seven, measured twice: with the first version of rounds.py and with the second. Which answer counts?

The rule was written before the second measurement (RULES.md, 28 December 2026, 13:00 UTC): the first answer stays if the middle value moves by no more than
0.03 and "clearly backwards" by no more than 5 percentage points. If either moves further, the second one counts.

Usage: python second_look.py FIRST SECOND OUT.json      (each holds one folder per merger, written by measure.py)
"""
import json, pathlib, sys

MIDDLE, CLEARLY = 0.03, 0.05


def brief(r):
    return {"chi_eff 5, 50, 95%": r["chi_eff 5, 50, 95%"], "backwards at all": r["backwards at all"], "clearly backwards": r["clearly backwards"],
            "independent samples": r["independent samples"], "detectors": r["detectors"], "lowest note (Hz)": r["lowest note (Hz)"]}


def main(first, second, out):
    res = {}
    for f in sorted(pathlib.Path(second).glob("*/result.json")):
        name = f.parent.name
        a, b = (brief(json.load(open(pathlib.Path(folder, name, "result.json")))) for folder in (first, second))
        middle, clearly = b["chi_eff 5, 50, 95%"][1] - a["chi_eff 5, 50, 95%"][1], b["clearly backwards"] - a["clearly backwards"]
        counts = "second" if abs(middle) > MIDDLE or abs(clearly) > CLEARLY else "first"
        res[name] = {"first": a, "second": b, "middle moved by": round(middle, 3), "clearly backwards moved by": round(clearly, 3), "which one counts": counts}
        show = lambda r: "{1:+.3f} ({0:+.2f} to {2:+.2f})".format(*r["chi_eff 5, 50, 95%"]) + f" {100 * r['backwards at all']:.1f}% / {100 * r['clearly backwards']:.1f}%, {r['independent samples']} samples"
        print(f"{name}  first {show(a)} | second {show(b)} | moved {middle:+.3f}, {100 * clearly:+.1f} points: the {counts} counts", "" if (a["detectors"], a["lowest note (Hz)"]) == (b["detectors"], b["lowest note (Hz)"]) else "OTHER DETECTORS OR NOTES")
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:4])
