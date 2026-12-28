"""Weigh the answers of measure.py with LVK's assumption about distance.

cogwheel takes a universe that stands still: mergers simply grow in number with the volume. LVK lets the universe expand, with equally many
mergers for every real volume and every year that passes there. That makes far mergers rarer. The difference is arithmetic on
the samples, so nothing has to be measured again. The weights from before stay in the file as weights_flat.

Usage: python distances.py RUN_DIR [RUN_DIR ...]
RUN_DIR holds samples.npz and result.json (from measure.py or pool.py). Folders that are weighed already are skipped, and so are unfinished ones.
measure.py calls expanding() itself since 28 December 2026, 04:15 UTC (see RULES.md).
"""
import json, os, pathlib, sys


def expanding(w, distance):
    """Weights W for a universe that stands still, turned into weights for LVK's expanding one. DISTANCE: luminosity distance (Mpc)."""
    from cogwheel.cosmology import comoving_to_luminosity_diff_vt_ratio
    w = w * comoving_to_luminosity_diff_vt_ratio(distance)
    return w / w.sum()


def again(folder):
    from measure import summary
    import numpy as np
    folder = pathlib.Path(folder)
    if not (folder / "result.json").exists():
        return "not finished"
    d, r = dict(np.load(folder / "samples.npz")), json.load(open(folder / "result.json"))
    if "weights_flat" in d:
        return "weighed already"
    d["weights_flat"], chi, q, far = d["weights"], d["chi_eff"], d["q"], d["d_luminosity"]
    d["weights"], d["weights_simple"] = expanding(d["weights"], far), expanding(d["weights_simple"], far)
    new = {**summary(chi, q, d["weights"]), "with the simpler recipe": summary(chi, q, d["weights_simple"]), "in a universe that stands still": summary(chi, q, d["weights_flat"])}
    if "true chi_eff" in r:
        c = r["true chi_eff"]
        new.update({"share of answer below the truth": round(float(d["weights"][chi < c].sum()), 3), "share of answer below the truth, simpler recipe": round(float(d["weights_simple"][chi < c].sum()), 3)})
    for name, write in (("samples.npz", lambda f: np.savez_compressed(f, **d)), ("result.json", lambda f: f.write(json.dumps({**r, **new}, indent=1).encode()))):
        with open(folder / (name + ".part"), "wb") as f:
            write(f)
    for name in ("result.json", "samples.npz"):                    # both or none: samples.npz, moved last, says that it is done
        os.replace(folder / (name + ".part"), folder / name)
    a, b = (new[k] if k else new for k in ("in a universe that stands still", None))
    return f"{a['chi_eff 5, 50, 95%'][1]:+.3f} -> {b['chi_eff 5, 50, 95%'][1]:+.3f} | backwards {a['backwards at all']:.3f} -> {b['backwards at all']:.3f} | clearly {a['clearly backwards']:.3f} -> {b['clearly backwards']:.3f}"


if __name__ == "__main__":
    for folder in sys.argv[1:]:
        print(pathlib.Path(folder).name, again(folder), flush=True)
