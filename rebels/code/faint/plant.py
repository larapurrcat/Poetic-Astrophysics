"""Fifty fake faint mergers with known spins, hidden in the recordings of the faint signals.

They answer two questions: how often does an ordinary faint pair look backwards to us, and how many backwards ones do we miss?

Usage: python plant.py SIGNALS.csv RAW_DIR OUT_DIR
Each fake borrows the recording, the weight and the loudness of one of our signals, and sits at least a minute away from it.
chi_eff runs in even steps from -0.6 to +0.4; mass ratio, tilt and sky position are random. Writes OUT_DIR/truths/*.json and
OUT_DIR/planted.jobs (one line per fake for measure.py).
"""
import csv, json, os, pathlib, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import measure as M                                               # before numpy: it limits numpy to one core
import h5py
import numpy as np

HOW_MANY, NEAR = 50, 60


def stretch(folder):
    """The seconds that every detector of a recording covers."""
    ends = []
    for f in folder.glob("?_*.hdf5"):
        with h5py.File(f, "r") as h:
            d = next(iter(h.values()))
            ends.append((float(d.attrs["x0"]), float(d.attrs["x0"]) + len(d) / 4096))
    return max(a for a, _ in ends), min(b for _, b in ends)


def draw(goal, mc, rng):
    """A random pair with the chirp mass and (within 0.01) the chi_eff we ask for."""
    n = 100000
    q, a1, a2 = rng.uniform(0.3, 1, n), rng.uniform(0, 0.99, n), rng.uniform(0, 0.99, n)
    c1, c2 = rng.uniform(-1, 1, (2, n))
    m1 = mc * (1 + q) ** 0.2 / q ** 0.6
    i = int(np.flatnonzero(abs((a1 * c1 + q * a2 * c2) / (1 + q) - goal) < 0.01)[0])
    f1, f2 = rng.uniform(0, 2 * np.pi, 2)
    s1, s2 = a1[i] * np.sqrt(1 - c1[i] ** 2), a2[i] * np.sqrt(1 - c2[i] ** 2)
    t = dict(m1=m1[i], m2=m1[i] * q[i], s1z=a1[i] * c1[i], s2z=a2[i] * c2[i], s1x_n=s1 * np.cos(f1), s1y_n=s1 * np.sin(f1), s2x_n=s2 * np.cos(f2),
             s2y_n=s2 * np.sin(f2), d_luminosity=1000.0, iota=np.arccos(rng.uniform(-1, 1)), phi_ref=rng.uniform(0, 2 * np.pi), psi=rng.uniform(0, np.pi),
             ra=rng.uniform(0, 2 * np.pi), dec=np.arcsin(rng.uniform(-1, 1)), f_ref=M.LOW_NOTE if mc > M.HEAVY else 70.0, l1=0.0, l2=0.0)
    return {k: float(v) for k, v in t.items()}


def main(table, raw, out):
    rng, out = np.random.default_rng(82), pathlib.Path(out).resolve()
    (out / "truths").mkdir(parents=True, exist_ok=True)
    rows = [r for r in csv.DictReader(open(table)) if len([*pathlib.Path(raw, r["name"]).glob("?_*.hdf5")]) >= 2]
    rows = [rows[i] for i in rng.choice(len(rows), HOW_MANY, replace=False)]
    jobs = []
    for k, (goal, r) in enumerate(zip(np.linspace(-0.6, 0.4, HOW_MANY), rows)):
        gps, (a, b) = float(r["gps"]), stretch(pathlib.Path(raw, r["name"]))
        spots = np.arange(a + 40, b - 40) - gps
        moment = float(rng.choice(spots[abs(spots) > NEAR]))
        ev, _, _ = M.load(raw, r["name"], gps + moment)
        while True:                                                          # LVK's recipe cannot follow a few pairs: draw again
            t = draw(goal, float(r["chirp_mass"]), rng)
            try:
                t["d_luminosity"] *= M.hide(ev, t) / float(r["snr"])         # move it until it is as loud as the signal it copies
                break
            except RuntimeError:
                pass
        json.dump(t, open(out / "truths" / f"{k:02d}.json", "w"))
        mc = float(r["chirp_mass"]) * np.exp(rng.normal(0, 0.05))            # the searches know the weight only roughly
        jobs.append(f"{raw} {r['name']} {gps} {mc:.1f} {out}/runs/{k:02d} --live 100 --inject {out}/truths/{k:02d}.json --offset {moment:.3f} --seed {k + 1}")
        print(k, r["name"], "chi_eff %.2f" % M.effective(t), "chirp mass %.1f" % float(r["chirp_mass"]), "loudness", r["snr"], "%+.0f s" % moment, flush=True)
    open(out / "planted.jobs", "w").write("\n".join(jobs) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
