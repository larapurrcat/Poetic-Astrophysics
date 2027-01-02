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
    """Each answer is weighed with the assumptions the fakes were drawn from (fair.py). LVK's starting assumptions are shown beside it."""
    from scipy.stats import binom
    from fair import fair_weights, random_chi, spread
    pool, rows = random_chi(0.3), []
    print("true chi_eff | fair answer: middle (90% range) | share of it below the truth | with LVK's starting assumptions")
    for f in sorted(pathlib.Path(runs).glob("*/result.json")):
        r, d = json.load(open(f)), np.load(f.with_name("samples.npz"))
        w = fair_weights(d, (-0.56, 0.56), (9.5, 13.5), (10, 13), pool=pool)
        lo, mid, hi = spread(d["chi_eff"], w)
        share = float(w[d["chi_eff"] < r["true chi_eff"]].sum())
        a, b, c = r["chi_eff 5, 50, 95%"]
        rows.append(dict(fake=f.parent.name, **{"true chi_eff": r["true chi_eff"], "true q": r["true q"], "loudness": r["loudness"], "low": round(lo, 3), "middle": round(mid, 3),
                         "high": round(hi, 3), "share below the truth": round(share, 3), "low (LVK's start)": a, "middle (LVK's start)": b, "high (LVK's start)": c}))
        print(f"{f.parent.name} {r['true chi_eff']:+.2f} | {mid:+.2f} ({lo:+.2f} to {hi:+.2f}) {'      ' if 0.05 < share < 0.95 else 'MISSED'} | {share:.2f} | {b:+.2f} ({a:+.2f} to {c:+.2f})")
    p, n = np.array([r["share below the truth"] for r in rows]), len(rows)
    inside = {w: int(((p > (1 - w) / 2) & (p < (1 + w) / 2)).sum()) for w in (0.5, 0.9)}
    for w, k in inside.items():
        lo, hi = binom.interval(0.95, n, w)
        print(f"truth inside the {w:.0%} range: {k} of {n} (a perfect ruler gives {lo:.0f} to {hi:.0f} in 95 of 100 tries)")
    lvk = sum(r["low (LVK's start)"] < r["true chi_eff"] < r["high (LVK's start)"] for r in rows)
    print(f"with LVK's starting assumptions: {lvk} of {n}")
    out = {"fakes": n, "truth inside the 90% range": inside[0.9], "truth inside the 50% range": inside[0.5], "rule": "at least 16 of 20",
           "inside the 90% range with LVK's starting assumptions": lvk, "each fake": rows}
    json.dump(out, open(pathlib.Path(runs, "score.json"), "w"), indent=1)


if __name__ == "__main__":
    {"make": make, "score": score}[sys.argv[1]](*sys.argv[2:])
