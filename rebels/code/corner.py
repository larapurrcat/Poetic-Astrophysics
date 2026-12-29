"""Look at one range of chirp masses at a time, and add the ranges up.

One net (rounds.py) cannot hold two places well: the main answer and a small, far corner with very good fits. So we cut the question in two.
Each net sees only chirp masses between LOW and HIGH (suns, as heard on Earth). Instead of sending out scouts it starts from what earlier runs of
measure.py have found there, with the rare finds made louder.
rounds.py counts only the throws of its last net. When a rare find of an earlier net only teaches, the net that happened to miss it can end up as the
last one. So here every throw counts, except those of the first LESSONS rounds: after each round a new net is made, it stays as it is while it throws, and
each throw is weighed by the net that made it. Each round is right on average, and so is the sum of all rounds.
The evidence counts every chirp mass from 5 to 200 suns as possible, whatever range a net looks at. So the evidences of two ranges that touch each
other add up, and each range weighs as much as its evidence.

Usage: python corner.py look LOW HIGH FOUND_DIR[,FOUND_DIR ...] RAW_DIR EVENT GPS CHIRP_MASS OUT_DIR --net ENOUGH [measure.py's other options]
       python corner.py join OUT_DIR RUN_DIR RUN_DIR [RUN_DIR ...]
       python corner.py share CUT OUT.json RUN_DIR [RUN_DIR ...]                 how much of each answer lies above a chirp mass of CUT suns, and how
       much belongs to the second story: those pairs, and all others that wobble hard and are seen from the side (4,000 samples drawn by weight)
"""
import json, pathlib, sys
import measure as M                                       # before numpy: it limits numpy to one core
import lalsimulation as ls
import numpy as np
import rounds

LESSONS, A_ROUND, KNOWN = 3, 1000, 1200                    # rounds that only teach, tries in a round; how many earlier finds we take from each run, twice


def known(net, found):
    """What earlier runs have found between LOW and HIGH, as teachers: once the way they count, and once with the rare ones made louder."""
    rng, x = np.random.default_rng(11), {k: [] for k in ("lnq", "a1", "c1", "a2", "c2", "view", "phase", "between", "lnm", "lnl")}
    for run in found:
        d = np.load(pathlib.Path(run) / "samples.npz")
        lnm = np.log((d["m1"] * d["m2"]) ** 0.6 / (d["m1"] + d["m2"]) ** 0.2)
        w = d["weights"] * ((lnm > np.log(net.span[0])) & (lnm < np.log(net.span[1])))
        if not w.any():
            continue
        for power in (1.0, 0.5):
            v = np.cumsum((w / w.sum()) ** power)
            pick, times = np.unique(np.searchsorted(v, (np.arange(KNOWN) + rng.random()) / KNOWN * v[-1]).clip(0, len(v) - 1), return_counts=True)
            for i, n in zip(pick, times):
                p = {k: float(d[k][i]) for k in ("iota", "s1x_n", "s1y_n", "s1z", "s2x_n", "s2y_n", "s2z", "m1", "m2", "f_ref")}
                jn, jl, tilt1, tilt2, between, a1, a2 = ls.SimInspiralTransformPrecessingWvf2PE(*p.values(), 0.0)
                view = np.cos(jn)
                one = dict(lnq=np.log(p["m2"] / p["m1"]), a1=min(a1, 0.989), c1=np.cos(tilt1), a2=min(a2, 0.989), c2=np.cos(tilt2), view=view,
                           phase=(jl - np.pi * (view < 0)) % rounds.ANGLES, between=between % rounds.ANGLES, lnm=lnm[i])
                one["lnl"] = net.like.lnlike_and_metadata(net.binary({k: np.array([z]) for k, z in one.items()}, 0, np.exp(lnm[i])))[0]
                for k, z in one.items():
                    x[k] += [z] * n
    x = {k: np.array(v) for k, v in x.items()}
    return {**x, "chi": net.chi_eff(x["lnq"], x["a1"], x["c1"], x["a2"], x["c2"])}


def look(low, high, found, *job):
    draw_pool = rounds.Net.draw_pool

    def narrow(net):
        net.span = max(net.span[0], float(low)), min(net.span[1], float(high))
        return draw_pool(net)

    def run(net, enough, most=30000, say=print):
        r = net.next_round()
        net.remember(r, net.round(r, rounds.FIRST)[0])
        net.trail = known(net, found.split(","))
        say(f"known: {len(np.unique(net.trail['lnl']))} binaries, below zero {np.mean(net.trail['chi'] < 0):.3f}")
        catch, extra = [], []
        for n in range(-LESSONS, most):
            r = net.next_round()
            x, e = net.round(r, A_ROUND)
            net.remember(r, x)                             # it teaches the next net after it has thrown, never itself
            if n < 0:
                continue
            catch.append(x)
            extra += e
            x = {k: np.concatenate([y[k] for y in catch]) for k in catch[0]}
            lnw, evidence = net.weigh(x, x["looked"])
            w = np.exp(lnw - lnw.max())
            worth, tries = w.sum() ** 2 / (w ** 2).sum(), len(w)
            say(f"{tries} count, worth {worth:.0f}, biggest single share {w.max() / w.sum():.3f}, below zero {w[x['chi'] < 0].sum() / w.sum():.3f}, evidence {evidence:.2f}, "
                f"last round alone: evidence {net.weigh(catch[-1], catch[-1]['looked'])[1]:.2f}")
            if worth >= enough or tries >= most:
                break
        keep = np.array([e is not None for e in extra]) & (w > 1e-7 * w.max())
        return x, w, keep, [extra[i] for i in np.flatnonzero(keep)], evidence, tries + rounds.FIRST + LESSONS * A_ROUND
    rounds.Net.draw_pool, rounds.Net.run = narrow, run
    sys.argv = ["measure.py", *job]
    M.main()


def join(out, *runs):
    d, r = [np.load(pathlib.Path(x) / "samples.npz") for x in runs], [json.load(open(pathlib.Path(x) / "result.json")) for x in runs]
    proof = np.array([x["ln evidence"] for x in r])
    share = np.exp(proof - proof.max()) / np.exp(proof - proof.max()).sum()
    joined = {k: np.concatenate([x[k] for x in d]) for k in d[0].files if all(k in x.files for x in d)}
    for name in {"weights", "weights_simple", "weights_flat"} & joined.keys():
        joined[name] = np.concatenate([s * x[name] / x[name].sum() for s, x in zip(share, d)])
    out = pathlib.Path(out)
    out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out / "samples.npz", **joined)
    lnm = [np.log((x["m1"] * x["m2"]) ** 0.6 / (x["m1"] + x["m2"]) ** 0.2) for x in d]
    res = {**{k: r[0][k] for k in ("event", "detectors", "lowest note (Hz)", "method", "spins described at (Hz)", "loudness") if k in r[0]}, "ranges of chirp mass joined": len(runs),
           **M.summary(joined["chi_eff"], joined["q"], joined["weights"]), "with the simpler recipe": M.summary(joined["chi_eff"], joined["q"], joined["weights_simple"]),
           "ln evidence": round(float(proof.max() + np.log(np.exp(proof - proof.max()).sum())), 2),
           "each range": [{"chirp mass (suns)": [round(float(np.exp(m.min())), 2), round(float(np.exp(m.max())), 2)], "share": round(float(s), 4), "chi_eff 5, 50, 95%": x["chi_eff 5, 50, 95%"],
                           "backwards at all": x["backwards at all"], "independent samples": x["independent samples"], "ln evidence": x["ln evidence"], "waves tried": x["waves tried"]}
                          for m, s, x in zip(lnm, share, r)],
           "best fit (ln likelihood)": max(x["best fit (ln likelihood)"] for x in r), "waves tried": sum(x["waves tried"] for x in r)}
    json.dump(res, open(out / "result.json", "w"))
    print(json.dumps(res, indent=1))


def share(cut, out, *runs):
    from darts import kind
    res = {}
    for run in map(pathlib.Path, runs):
        d = dict(np.load(run / "samples.npz"))
        d["mchirp"] = (d["m1"] * d["m2"]) ** 0.6 / (d["m1"] + d["m2"]) ** 0.2
        w = d["weights"] / d["weights"].sum()
        there = d["mchirp"] > float(cut)
        side = lambda k: {**{name: v for name, v in M.summary(d["chi_eff"][k], d["q"][k], w[k]).items() if name in ("chi_eff 5, 50, 95%", "backwards at all", "clearly backwards", "independent samples")},
                          "chirp mass (suns)": round(float(np.average(d["mchirp"][k], weights=w[k])), 2)}
        drawn, back = np.unique(np.random.default_rng(1).choice(len(w), 4000, p=w), return_inverse=True)
        second, chi = np.array([kind(d, i, cut) != "usual" for i in drawn])[back], d["chi_eff"][drawn][back]
        story = lambda k: {"share": round(float(k.mean()), 3), "backwards at all": round(float((chi[k] < 0).mean()), 3), "clearly backwards": round(float((chi[k] < -0.1).mean()), 3)}
        res[run.name] = {"share above": round(float(w[there].sum()), 4), "error of the share": round(float(np.sqrt(np.sum(w ** 2 * (there - w[there].sum()) ** 2))), 4), "above": side(there) if there.any() else None,
                         "below": side(~there) if not there.all() else None, "all": side(w > 0), "first story": story(~second), "second story": story(second)}
    json.dump({f"cut at a chirp mass of {cut} suns, as heard on Earth": res}, open(out, "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    {"look": look, "join": join, "share": share}[sys.argv[1]](*sys.argv[2:])
