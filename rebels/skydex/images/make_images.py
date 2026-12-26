"""The data behind the two pictures of the Skydex entry.

  cutout.webp  seven strips of real data, one per rebel: loudness against time (last 0.42 s before the merger to 0.06 s
               after) and pitch (24-400 Hz), averaged over the two LIGO detectors, same colour scale in every strip
  hills.json   for chart.html: where each rebel's effective spin may lie, and the average of the other 290 mergers

Usage: python make_images.py GLITCH_DIR SAMPLES_DIR ../../results/census.csv OUT_DIR
(GLITCH_DIR is what ../../code/glitch_check.py writes. Then open chart.html next to hills.json and save it as an image.)
"""
import csv, json, os, sys
import numpy as np
from matplotlib import colormaps
from PIL import Image
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import gaussian_filter1d

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "code"))
from glitch_check import q_energy
from scorecard import EVENTS

SIZE, GAP, LOUDEST = 1024, 6, 10            # px, px, energy shown as full yellow (quiet noise averages 1)


def strip(glitch_dir, event, width, height):
    pitch = np.geomspace(20, 512, 150)
    energy = 0
    for det in ("H1", "L1"):
        z = np.load(os.path.join(glitch_dir, f"{event}_{det}_white.npz"))
        t = z["t"].astype(float)
        energy = energy + q_energy(z["data"].astype(float), pitch, 8.0) / 2
    near = np.abs(t) < 0.6
    look = RegularGridInterpolator((np.log(pitch), t[near]), energy[:, near].astype(float))
    y, x = np.linspace(np.log(400), np.log(24), height), np.linspace(-0.42, 0.06, width)
    e = look(np.stack(np.meshgrid(y, x, indexing="ij"), -1))
    return (colormaps["viridis"](np.clip(e / LOUDEST, 0, 1))[..., :3] * 255 + 0.5).astype(np.uint8)


def hill(samples, step=0.005, smooth=0.02):
    edges = np.arange(-1 - step / 2, 1 + step, step)
    h = gaussian_filter1d(np.histogram(samples, edges)[0].astype(float), smooth / step)
    return h / (h.sum() * step)


def main():
    glitch_dir, samples_dir, census, out = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    img = np.zeros((SIZE, SIZE, 3), np.uint8)
    cuts = np.round(np.linspace(0, SIZE + GAP, len(EVENTS) + 1)).astype(int)
    for ev, a, b in zip(EVENTS, cuts[:-1], cuts[1:]):
        img[a:b - GAP] = strip(glitch_dir, ev, SIZE, b - GAP - a)
    Image.fromarray(img).resize((512, 512), Image.LANCZOS).save(os.path.join(out, "cutout.webp"), quality=86, method=6)

    hills, others = {"x": np.round(np.linspace(-1, 1, 401), 3).tolist()}, []
    for r in csv.DictReader(open(census)):
        if float(r["m2_source"]) <= 3:
            continue                                                       # not a black hole pair
        s = np.load(os.path.join(samples_dir, r["event"] + ".npz"), allow_pickle=True)["chi_eff"]
        h = hill(s[np.isfinite(s)])
        if r["event"] in EVENTS:
            hills[r["event"]] = np.round(h, 4).tolist()
        else:
            others.append(h)
    mean = np.mean(others, 0)
    hills["others"] = np.round(mean, 4).tolist()
    print(len(others), "others, average chance of a negative effective spin:", round(float(mean[:200].sum() * 0.005), 3))
    json.dump(hills, open(os.path.join(out, "hills.json"), "w"))


if __name__ == "__main__":
    main()
