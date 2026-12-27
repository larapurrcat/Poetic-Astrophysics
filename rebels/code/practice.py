"""The practice run: can measure.py read back spins that we know? Twenty fake mergers, hidden in real noise.

  python practice.py make  RAW_DIR OUT_DIR     the 20 hidden mergers (OUT_DIR/truths) and the list of runs (OUT_DIR/practice.jobs)
  python practice.py score OUT_DIR/runs        how often the truth lies inside the answer

They look like GW241110: chirp mass 9.5 to 13.5 suns, mass ratio 0.3 to 1, loudness (signal-to-noise ratio) 10 to 13, any
sky position and tilt. Their chi_eff runs in even steps from -0.55 to +0.55. The recording is the one that holds GW241110
itself, at 20 moments up to 32 minutes before or after it. Run every line of practice.jobs with python measure.py.
"""
import json, os, pathlib, sys
import numpy as np

EVENT, GPS, LOWEST = "GW241110_124123", 1415277701.6666, "20,30,20"


def draw():
    rng, n = np.random.default_rng(241110), 200000
    mc, q = rng.uniform(9.5, 13.5, n), rng.uniform(0.3, 1, n)
    m1 = mc * (1 + q) ** 0.2 / q ** 0.6
    m2 = m1 * q
    a1, a2 = rng.uniform(0, 0.99, (2, n))
    c1, c2 = rng.uniform(-1, 1, (2, n))
    f1, f2 = rng.uniform(0, 2 * np.pi, (2, n))
    chi = (m1 * a1 * c1 + m2 * a2 * c2) / (m1 + m2)
    moments = [o for o in np.linspace(-1900, 1900, 22) if abs(o) > 70][:20]
    rng.shuffle(moments)
    used, out = set(), []
    for goal, moment in zip(np.linspace(-0.55, 0.55, 20), moments):
        i = int(rng.choice([x for x in np.flatnonzero(abs(chi - goal) < 0.01) if x not in used]))
        used.add(i)
        s1, s2 = a1[i] * np.sqrt(1 - c1[i] ** 2), a2[i] * np.sqrt(1 - c2[i] ** 2)
        t = dict(m1=m1[i], m2=m2[i], s1z=a1[i] * c1[i], s2z=a2[i] * c2[i], s1x_n=s1 * np.cos(f1[i]), s1y_n=s1 * np.sin(f1[i]),
                 s2x_n=s2 * np.cos(f2[i]), s2y_n=s2 * np.sin(f2[i]), d_luminosity=700.0, iota=float(np.arccos(rng.uniform(-1, 1))),
                 phi_ref=rng.uniform(0, 2 * np.pi), psi=rng.uniform(0, np.pi), ra=rng.uniform(0, 2 * np.pi),
                 dec=float(np.arcsin(rng.uniform(-1, 1))), f_ref=50.0, l1=0.0, l2=0.0)
        out.append(({k: float(v) for k, v in t.items()}, float(moment), float(rng.uniform(10, 13)), float(mc[i])))
    return out


def make(raw, out):
    import measure as M
    out = pathlib.Path(out).resolve()
    (out / "truths").mkdir(parents=True, exist_ok=True)
    jobs = []
    for k, (t, moment, loudness, mc) in enumerate(draw()):
        ev, _, _ = M.load(raw, EVENT, GPS + moment, fmin=LOWEST)
        t["d_luminosity"] *= M.hide(ev, t) / loudness                        # move it until it is as loud as planned
        json.dump(t, open(out / "truths" / f"{k:02d}.json", "w"))
        print(k, "chi_eff %.2f" % M.effective(t), "loudness %.1f" % loudness, "distance %.0f Mpc" % t["d_luminosity"], flush=True)
        jobs.append(f"{raw} {EVENT} {GPS} {mc:.1f} {out}/runs/{k:02d} --fmin {LOWEST} --live 250 --inject {out}/truths/{k:02d}.json --offset {moment:.3f} --seed {k + 1}")
    open(out / "practice.jobs", "w").write("\n".join(jobs) + "\n")


def score(runs):
    from scipy.stats import binom, kstest
    R = [json.load(open(f)) for f in sorted(pathlib.Path(runs).glob("*/result.json"))]
    print("true chi_eff | our answer: middle (90% range) | chance clearly backwards | share of the answer below the truth")
    for r in R:
        lo, mid, hi = r["chi_eff 5, 50, 95%"]
        print(f"{r['true chi_eff']:+.2f} | {mid:+.2f} ({lo:+.2f} to {hi:+.2f}) {'' if lo <= r['true chi_eff'] <= hi else 'MISSED'} | {r['clearly backwards']:.2f} | {r['share of answer below the truth']:.2f}")
    p = np.array([r["share of answer below the truth"] for r in R])
    n, inside = len(R), {w: int(((p > (1 - w) / 2) & (p < (1 + w) / 2)).sum()) for w in (0.5, 0.9)}
    for w, k in inside.items():
        lo, hi = binom.interval(0.95, n, w)
        print(f"truth inside the {w:.0%} range: {k} of {n} (a perfect ruler gives {lo:.0f} to {hi:.0f} in 95 of 100 tries)")
    print("are the shares spread evenly, as they should be? p = %.2f" % kstest(p, "uniform").pvalue)
    err = np.array([r["chi_eff 5, 50, 95%"][1] - r["true chi_eff"] for r in R])
    print("middle minus truth: average %+.3f, typical size %.3f" % (err.mean(), np.sqrt((err ** 2).mean())))
    false = [r for r in R if r["true chi_eff"] > -0.1 and r["clearly backwards"] > 0.9]
    print("called clearly backwards at 90% or more although it is not:", len(false))


if __name__ == "__main__":
    {"make": make, "score": score}[sys.argv[1]](*sys.argv[2:])
