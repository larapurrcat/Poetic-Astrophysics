"""The data behind the pictures of the Skydex entry.

  cutout.webp        seven strips of real data, one per event: loudness against time (last 0.42 s before the merger to
                     0.06 s after) and pitch (24-400 Hz), averaged over the two LIGO detectors, same colour scale everywhere
  cutout-1..7.webp   the same picture with one event lit at a time (Skydex cycles through them)
  figure.json        for chart.html: where each effective spin may lie, from the recording alone, from our own measurement and once
                     LVK's two crowd models weigh in (their average), and how backwards each of the 1,000 hidden ordinary mergers looks

Usage: python make_images.py GLITCH_DIR SAMPLES_DIR RESULTS_DIR OUR_RUN ChiEffMixture_VarCut1.h5 GTWOU_DIR OUT_DIR
(GLITCH_DIR is what ../../code/glitch_check.py writes, RESULTS_DIR is ../../results, OUR_RUN is the folder that measure.py wrote for
GW241110, GTWOU_DIR comes from ../../code/lvk_gtwou.py. Then open chart.html next to figure.json and save it as an image.)
"""
import csv, json, os, sys
import numpy as np
from matplotlib import colormaps
from PIL import Image
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import gaussian_filter1d

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "code"))
from crowd_odds import Crowds
from glitch_check import q_energy
from scorecard import EVENTS

SIZE, GAP, LOUDEST = 1024, 6, 10            # px, px, energy shown as full yellow (quiet noise averages 1)
DIM = 0.3                                   # brightness of the strips that wait their turn
STEP, SMOOTH = 0.005, 0.02                  # of the hills, in effective spin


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
    return colormaps["viridis"](np.clip(e / LOUDEST, 0, 1))[..., :3]


def hill(samples, weights=None):
    edges = np.arange(-1 - STEP / 2, 1 + STEP, STEP)
    h = gaussian_filter1d(np.histogram(samples, edges, weights=weights)[0].astype(float), SMOOTH / STEP)
    return h / (h.sum() * STEP)


def cutouts(glitch_dir, out):
    cuts = np.round(np.linspace(0, SIZE + GAP, len(EVENTS) + 1)).astype(int)
    strips = [strip(glitch_dir, ev, SIZE, b - GAP - a) for ev, a, b in zip(EVENTS, cuts[:-1], cuts[1:])]
    for lit in range(len(EVENTS) + 1):                                     # 0: all of them
        img = np.zeros((SIZE, SIZE, 3))
        for i, (s, a) in enumerate(zip(strips, cuts), 1):
            img[a:a + len(s)] = s * (1 if lit in (0, i) else DIM)
        img = Image.fromarray((img * 255 + 0.5).astype(np.uint8)).resize((512, 512), Image.LANCZOS)
        img.save(os.path.join(out, f"cutout-{lit}.webp" if lit else "cutout.webp"), quality=86, method=6)


def chart(samples_dir, results, our_run, crowds):
    percent = lambda v: int(float(v) + 0.5)
    card = {r["event"]: r for r in csv.DictReader(open(os.path.join(results, "scorecard.csv")))}
    fig = {"x": np.round(np.linspace(-1, 1, 401), 3).tolist(), "events": []}
    for ev in EVENTS:
        z, r = np.load(os.path.join(samples_dir, ev + ".npz"), allow_pickle=True), card[ev]
        w = crowds.weights(ev, z["chi_eff"], z["mass_ratio"], z["mass_1_source"])
        low, high = sorted(percent(r["clearly_" + k]) for k in ("lvk_ChiEffMixture", "lvk_GTwoU"))
        fig["events"].append({"name": ev[:8], "suns": f"{r['m1_suns']} + {r['m2_suns']} suns", "alone": np.round(hill(z["chi_eff"]), 4).tolist(),
                              "crowd": np.round(hill(z["chi_eff"], (w["lvk_a"].mean(0) + w["lvk_b"].mean(0)) / 2), 4).tolist(),
                              "clearly_alone": f"{percent(r['clearly_own_data'])}%",
                              "clearly_ours": f"{percent(r['clearly_our_measurement'])}%" if r["clearly_our_measurement"] else "",
                              "clearly_crowd": f"{low}%" if low == high else f"{low}\u2013{high}%"})
    ours, d = json.load(open(os.path.join(our_run, "result.json"))), np.load(os.path.join(our_run, "samples.npz"))
    fig["events"][0]["own"] = np.round(hill(d["chi_eff"], d["weights"]), 4).tolist()
    fig["ours"] = {"backwards": f"{100 * ours['backwards at all']:.1f}%", "clearly": f"{percent(100 * ours['clearly backwards'])}%"}
    test = json.load(open(os.path.join(results, "checks", "false_alarm_test.json")))
    fig["edge"], fig["beyond"] = test["GW241110"]["edge"], test["as backwards as GW241110"]["edge"]
    fig["fakes"] = [round(float(r["edge"]), 2) for r in csv.DictReader(open(os.path.join(results, "checks", "false_alarm_fakes.csv")))]
    return fig


def main():
    glitch_dir, samples_dir, results, our_run, mixture_file, gtwou_dir, out = sys.argv[1:8]
    os.makedirs(out, exist_ok=True)
    cutouts(glitch_dir, out)
    json.dump(chart(samples_dir, results, our_run, Crowds(mixture_file, gtwou_dir)), open(os.path.join(out, "figure.json"), "w"))


if __name__ == "__main__":
    main()
