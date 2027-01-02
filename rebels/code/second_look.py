"""The seven, measured twice: with the first version of rounds.py and with the second. Which answer counts?

The rule was written before the second measurement (RULES.md, 28 December 2026, 13:00 UTC): the first answer stays if the middle value moves by no more than
0.03 and "clearly backwards" by no more than 5 percentage points. If either moves further, the second one counts.
For GW230723 and GW240920 the second measurement leaned on a few lucky throws. There the one with the bells (bells.py) takes its place (RULES.md, 20:43 UTC).

Usage: python second_look.py FIRST SECOND OUT.json [BELLS]      (each holds one folder per merger, written by measure.py)
"""
import json, pathlib, sys

MIDDLE, CLEARLY = 0.03, 0.05


def brief(r):
    return {"chi_eff 5, 50, 95%": r["chi_eff 5, 50, 95%"], "backwards at all": r["backwards at all"], "clearly backwards": r["clearly backwards"],
            "independent samples": r["independent samples"], "detectors": r["detectors"], "lowest note (Hz)": r["lowest note (Hz)"]}


def main(first, second, out, bells=None):
    res = {}
    for f in sorted(pathlib.Path(second).glob("*/result.json")):
        name = f.parent.name
        looks = {k: pathlib.Path(folder, name, "result.json") for k, folder in (("first", first), ("second", second), ("bells", bells)) if folder}
        looks = {k: brief(json.load(open(path))) for k, path in looks.items() if path.exists()}
        a, (last, b) = looks["first"], list(looks.items())[-1]
        middle, clearly = b["chi_eff 5, 50, 95%"][1] - a["chi_eff 5, 50, 95%"][1], b["clearly backwards"] - a["clearly backwards"]
        counts = last if abs(middle) > MIDDLE or abs(clearly) > CLEARLY else "first"
        res[name] = {**looks, "middle moved by": round(middle, 3), "clearly backwards moved by": round(clearly, 3), "which one counts": counts}
        show = lambda r: "{1:+.3f} ({0:+.2f} to {2:+.2f})".format(*r["chi_eff 5, 50, 95%"]) + f" {100 * r['backwards at all']:.1f}% / {100 * r['clearly backwards']:.1f}%, {r['independent samples']} samples"
        same = len({(r["detectors"], *r["lowest note (Hz)"]) for r in looks.values()}) == 1
        print(name, " | ".join(f"{k} {show(r)}" for k, r in looks.items()), f"| moved {middle:+.3f}, {100 * clearly:+.1f} points: the {counts} one counts", "" if same else "OTHER DETECTORS OR NOTES")
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:5])
