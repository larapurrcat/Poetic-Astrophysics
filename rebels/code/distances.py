"""Weigh the answers of measure.py with LVK's assumption about distance.

cogwheel takes a universe that stands still: mergers simply grow in number with the volume. LVK lets the universe expand, with equally many
mergers for every real volume and every year that passes there. That makes far mergers rarer. The difference is arithmetic on
the samples, so nothing has to be measured again. The weights from before stay in the file as weights_flat.

Usage: python distances.py RUN_DIR [RUN_DIR ...]
RUN_DIR holds samples.npz and result.json (from measure.py or pool.py). Folders that are weighed already are skipped, and so are unfinished ones.
measure.py did it itself from 28 December 2026, 04:15 UTC (see RULES.md). Since the second version of rounds.py it starts from LVK's universe right away,
and standing_still() goes the other way.
"""
import json, os, pathlib, sys

FARTHEST = 15_000                                        # Mpc, as far as cogwheel looks


def expanding(w, distance):
    """Weights W for a universe that stands still, turned into weights for LVK's expanding one. DISTANCE: luminosity distance (Mpc)."""
    from cogwheel.cosmology import comoving_to_luminosity_diff_vt_ratio
    w = w * comoving_to_luminosity_diff_vt_ratio(distance)
    return w / w.sum()


def standing_still(w, lnl, h_h, distance):
    """The way back: weights W for LVK's universe, turned into weights for one that stands still. A sample knows how its fit changes when the pair moves closer or
    further away, so each one is judged over all distances, not only by the one it was drawn with. That is the same on average, with less noise."""
    import numpy as np
    from cogwheel.cosmology import comoving_to_luminosity_diff_vt_ratio
    now, r = np.sqrt(h_h), np.linspace(0.02, 60, 3000)                                          # r: loudness
    best, reach, rarer = lnl / now + now / 2, now * distance, np.empty(len(now))                  # the loudness at which each wave fits best; loudness times distance
    grid = np.linspace(1, FARTHEST, 15000)
    ratio = comoving_to_luminosity_diff_vt_ratio(grid)
    for i in range(0, len(now), 1000):
        b, c = best[i:i + 1000, None], reach[i:i + 1000, None]
        flat = np.exp(-0.5 * (r - b) ** 2) * r ** -4.0 * (r > c / FARTHEST)                    # even in volume, seen as loudness
        rarer[i:i + 1000] = (flat * np.interp(c / r, grid, ratio)).sum(1) / flat.sum(1)
    return w / rarer / (w / rarer).sum()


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
