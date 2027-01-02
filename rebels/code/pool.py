"""Join several runs of measure.py on the same merger into one answer. Each run counts by what its catch is worth, just as the
nets inside one run do (rounds.py). For mergers that wobble so much that one run catches few waves that fit.

Usage: python pool.py OUT_DIR RUN_DIR RUN_DIR [RUN_DIR ...]     (runs of measure.py --net with different --seed)
       python pool.py all OUT RUNS RUNS [RUNS ...]              (whole folders with one run per merger: joins the runs of the same name,
                                                                 and links to the run itself where there is only one)
"""
import json, pathlib, sys
from measure import summary                                        # before numpy: it limits numpy to one core
import numpy as np


def main(out, *runs):
    d, r = [np.load(pathlib.Path(x) / "samples.npz") for x in runs], [json.load(open(pathlib.Path(x) / "result.json")) for x in runs]
    joined = {k: np.concatenate([x[k] for x in d]) for k in d[0].files if all(k in x.files for x in d)}
    for name in {"weights", "weights_simple", "weights_flat"} & joined.keys():
        w = [x[name] / x[name].sum() for x in d]
        trust = np.array([1 / np.sum(x ** 2) for x in w])
        joined[name] = np.concatenate([t * x for t, x in zip(trust / trust.sum(), w)])
    out = pathlib.Path(out)
    out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out / "samples.npz", **joined)
    chi, q = joined["chi_eff"], joined["q"]
    same = {k: r[0][k] for k in ("event", "detectors", "lowest note (Hz)", "method", "spins described at (Hz)", "loudness", "true chi_eff", "true q") if k in r[0]}
    worth, proof = np.array([1 / np.sum((x["weights"] / x["weights"].sum()) ** 2) for x in d]), np.array([x["ln evidence"] for x in r])
    res = {**same, "runs joined": len(runs), **summary(chi, q, joined["weights"]), "with the simpler recipe": summary(chi, q, joined["weights_simple"]),
           "ln evidence": round(float(proof.max() + np.log(worth / worth.sum() @ np.exp(proof - proof.max()))), 2),
           "each run: chi_eff 5, 50, 95%": [x["chi_eff 5, 50, 95%"] for x in r], "each run: backwards at all": [x["backwards at all"] for x in r],
           "each run: clearly backwards": [x["clearly backwards"] for x in r], "each run: ln evidence": [x["ln evidence"] for x in r],
           "best fit (ln likelihood)": max(x["best fit (ln likelihood)"] for x in r), "waves tried": sum(x["waves tried"] for x in r)}
    json.dump(res, open(out / "result.json", "w"))
    return res


def folders(out, *runs):
    out = pathlib.Path(out)
    out.mkdir(parents=True, exist_ok=True)
    for first in sorted(pathlib.Path(runs[0]).glob("*/result.json")):
        name = first.parent.name
        same = [pathlib.Path(r, name).resolve() for r in runs if pathlib.Path(r, name, "result.json").exists()]
        if (out / name).is_symlink():
            (out / name).unlink()
        if len(same) == 1:
            (out / name).symlink_to(same[0])
        else:
            r = main(out / name, *same)
            print(name, "runs", len(same), "| chi_eff", r["chi_eff 5, 50, 95%"], "| backwards, clearly", r["backwards at all"], r["clearly backwards"], "| each", r["each run: backwards at all"], "| samples", r["independent samples"])


if __name__ == "__main__":
    if sys.argv[1] == "all":
        folders(*sys.argv[2:])
    else:
        print(json.dumps(main(*sys.argv[1:]), indent=1))
