"""What LVK's own samples of a merger can tell us about our search, and about second stories.

judge: LVK and we start from the same recording, the same waves and the same assumptions. Two things differ: the program that looks for the binaries that fit, and
the estimate of the noise. This takes the first difference away. We don't search at all. We take a few thousand of LVK's samples and let each one count by how
much better it fits with our noise curve than with LVK's. If that gives the same answer as our own search, our search has missed nothing that LVK found.
The fit is a sum over many distances, moments and directions in the sky, made by throwing dice. Now and then it misses its peak, and one sample seems to count a hundred
times more than all others. So samples whose two fits differ by more than ODD times the usual scatter are calculated AGAIN more times, and the average counts.

hills: a recording that can be told in two ways often gives two hills in the chirp mass. This finds them: a hill counts if the valley next to it is at least VALLEY times
lower, and if it holds at least SMALLEST of all samples.

aside: which part of an answer are pairs that wobble hard and are seen from the side, and do they spin the same way as the rest? For LVK's samples and for our own runs.

Usage: python lvk_samples.py fetch EVENT ZENODO_RECORD WAVES OUT.npz                     WAVES: IMRPhenomXPHM or SEOBNRv5PHM, for example
       python lvk_samples.py judge LVK.npz RAW_DIR RUN_DIR GPS CHIRP_MASS CURVE.npz OUT.json [HOW_MANY [ISLAND]]
       python lvk_samples.py hills OUT.json LVK.npz [LVK.npz ...]
       python lvk_samples.py aside OUT.json LVK.npz[,LVK.npz ...],RUN_DIR[,RUN_DIR ...] [the same for the next event ...]
RUN_DIR is what measure.py wrote (the same detectors and lowest notes are used), CURVE.npz comes from out_of_tune.py fetch. HOW_MANY samples: 2500. With ISLAND (suns, as
heard on Earth) the result also says how much of the answer lies above that chirp mass. The OUT.json of judge collects all files it has judged, by name.
"""
import json, os, pathlib, subprocess, sys

ODD, AGAIN = 5, 7
SMOOTH, VALLEY, SMALLEST = 0.25, 1.5, 0.005               # hills: how much we smooth (in units of the scatter of all samples), the shallowest valley and the smallest hill that count


def fetch(event, record, waves, out):
    import fsspec, h5py, numpy as np
    from fetch_samples import COLUMNS, read_table
    page = subprocess.run(["curl", "-sfL", "--retry", "4", f"https://zenodo.org/api/records/{record}"], capture_output=True, check=True, timeout=300).stdout
    files = {f["key"]: f["links"]["self"] for f in json.loads(page)["files"] if event in f["key"] and f["key"].endswith((".h5", ".hdf5"))}
    name = sorted(files, key=lambda k: "combined" not in k)[0]
    with fsspec.filesystem("https", block_size=2 ** 20).open(files[name], "rb", cache_type="blockcache") as fh, h5py.File(fh, "r") as f:
        run = next(k for k in f if waves in k)
        d = read_table(f[run]["posterior_samples"], files[name])
        np.savez_compressed(out, **{c: np.asarray(d[c], float) for c in COLUMNS if c in d.dtype.names})
    print(name, run, len(d), "samples")


def verdict(d, i, gain, island=None):
    """D: LVK's samples, I: which of them we judged, GAIN: how much better each one fits (ln likelihood) with our noise curve than with LVK's."""
    import numpy as np
    import measure as M
    good = np.isfinite(gain)                              # LVK's recipe for the waves cannot follow a few extreme pairs with our settings
    chi, q, w = d["chi_eff"][i][good], d["mass_ratio"][i][good], np.exp(gain[good] - np.median(gain[good]))
    few = ("chi_eff 5, 50, 95%", "backwards at all", "clearly backwards", "independent samples")

    def look(x):
        s = M.summary(chi, q, x)
        there = {f"chirp mass above {island} suns": round(float(x[d["chirp_mass"][i][good] > float(island)].sum() / x.sum()), 4)} if island else {}
        return {**{k: s[k] for k in few}, **there}
    return {"samples": int(good.sum()), "as LVK has them": look(np.ones(len(chi))), "with our noise curve": look(w), "scatter of the difference (ln)": round(float(np.std(gain[good])), 2)}


def judge(lvk, raw, run, gps, mchirp, curve, out, how_many="2500", island=None):
    import measure as M                                   # before numpy: it limits numpy to one core
    import lal, lalsimulation as ls, numpy as np
    from cogwheel.data import highpass_filter
    from scipy.special import logsumexp
    first, name, d, curve = json.load(open(pathlib.Path(run) / "result.json")), pathlib.Path(lvk).stem, dict(np.load(lvk)), np.load(curve)
    low = first["lowest note (Hz)"]
    ev, dets, _ = M.load(raw, first["event"], float(gps), first["detectors"], ",".join(str(dict(zip(first["detectors"], low)).get(x, 20)) for x in "HLV"))
    like = M.set_up(ev, float(mchirp)).likelihood
    i = np.sort(np.random.default_rng(4).choice(len(d["chi_eff"]), int(how_many), replace=False))

    def binary(k):
        """One of LVK's samples in the words cogwheel uses. LVK describes the spins at the moment the pair sings 20 Hz."""
        m1, m2 = d["mass_1"][k], d["mass_2"][k]
        iota, s1x, s1y, s1z, s2x, s2y, s2z = ls.SimInspiralTransformPrecessingNewInitialConditions(
            *(float(d[x][k]) for x in ("theta_jn", "phi_jl", "tilt_1", "tilt_2", "phi_12", "a_1", "a_2")), m1 * lal.MSUN_SI, m2 * lal.MSUN_SI, 20.0, 0.0)
        return dict(m1=m1, m2=m2, s1z=s1z, s2z=s2z, s1x_n=s1x, s1y_n=s1y, s2x_n=s2x, s2y_n=s2y, iota=iota, f_ref=20.0, l1=0.0, l2=0.0)
    pairs, strain, f = [binary(k) for k in i], ev.strain.copy(), ev.frequencies
    curves = ev.wht_filter.copy(), np.array([highpass_filter(f, lo) / np.sqrt(np.interp(f, *curve["noise_" + x].T)) for x, lo in zip(dets, low)])

    def fits(which):
        """With our noise curve (first row) and with LVK's."""
        res = []
        for noise_filter in curves:
            ev.wht_filter = noise_filter
            ev._set_strain(strain)
            like._set_summary()
            res.append([like.lnlike_and_metadata(pairs[k])[0] for k in which])
        return np.array(res)
    both = fits(range(len(pairs)))
    gain = np.where(np.isfinite(both).all(0), both[0] - both[1], np.nan)
    off = np.abs(gain - np.nanmedian(gain))
    odd = np.flatnonzero(off > ODD * 1.4826 * np.nanmedian(off))
    if len(odd):
        more = np.concatenate([both[None][:, :, odd], [fits(odd) for _ in range(AGAIN)]])
        gain[odd] = np.subtract(*(logsumexp(more, 0) - np.log(len(more))))
    res = json.load(open(out)) if os.path.exists(out) else {}
    res[name] = {**verdict(d, i, gain, island), "calculated again": len(odd)}
    json.dump(res, open(out, "w"), indent=1)
    print(name, json.dumps(res[name], indent=1))


def hills(out, *files):
    import numpy as np
    from scipy.ndimage import gaussian_filter1d
    from scipy.signal import find_peaks
    res = {}
    for name in files:
        d = np.load(name)
        mass, chi = np.log(d["chirp_mass"]), d["chi_eff"]
        scatter = 1.4826 * np.median(np.abs(mass - np.median(mass)))
        edges = np.arange(mass.min() - 3 * scatter, mass.max() + 3 * scatter, scatter / 40)
        count = np.histogram(mass, edges)[0]
        height = gaussian_filter1d(count.astype(float), 40 * SMOOTH)
        tops = find_peaks(height)[0]
        cuts = [0] + [i + int(np.argmin(height[i:j])) for i, j in zip(tops, tops[1:])] + [len(count)]
        hill = [[i, j, height[top]] for i, j, top in zip(cuts, cuts[1:], tops)]           # from, to, height of the top
        while len(hill) > 1:                                          # join neighbours without a real valley between them, and hills with hardly any samples
            dip = [min(x[2], y[2]) / max(height[y[0]], 1e-9) / VALLEY for x, y in zip(hill, hill[1:])]
            size = [min(count[slice(*x[:2])].sum(), count[slice(*y[:2])].sum()) / len(mass) / SMALLEST for x, y in zip(hill, hill[1:])]
            worst = min(range(len(dip)), key=lambda k: min(dip[k], size[k]))
            if min(dip[worst], size[worst]) >= 1:
                break
            x, y = hill[worst], hill.pop(worst + 1)
            hill[worst] = [x[0], y[1], max(x[2], y[2])]
        res[pathlib.Path(name).stem] = [{"chirp mass (suns, as heard on Earth)": [round(float(np.exp(max(edges[i], mass.min()))), 2), round(float(np.exp(min(edges[j], mass.max()))), 2)],
                                         "share of the samples": round(float(count[i:j].sum() / len(mass)), 4), "chi_eff": round(float(np.median(chi[(mass >= edges[i]) & (mass < edges[j])])), 2)}
                                        for i, j, _ in hill]
        print(pathlib.Path(name).stem, *(f"{h['chirp mass (suns, as heard on Earth)']} {100 * h['share of the samples']:.1f}% chi_eff {h['chi_eff']:+.2f}" for h in res[pathlib.Path(name).stem]), sep=" | ")
    json.dump(res, open(out, "w"), indent=1)


def aside(out, *events):
    import measure                                                    # before numpy: it limits numpy to one core
    import numpy as np
    from darts import kind
    res = {}
    for files in events:
        rows = {}
        for name in map(pathlib.Path, files.split(",")):
            if name.suffix == ".npz":
                d = np.load(name)
                side, chi, label = (np.abs(np.cos(d["theta_jn"])) < 0.3) & (d["chi_p"] > 0.35), d["chi_eff"], "LVK, " + name.stem
            else:
                d = dict(np.load(name / "samples.npz"))
                drawn, back = np.unique(np.random.default_rng(1).choice(len(d["weights"]), 4000, p=d["weights"] / d["weights"].sum()), return_inverse=True)
                side, chi, label = np.array([kind(d, i, None) != "usual" for i in drawn])[back], d["chi_eff"][drawn][back], "ours, " + "/".join(name.parts[-2:])
            rows[label] = {"seen from the side, wobbling": round(float(side.mean()), 3), "of those, backwards": round(float((chi[side] < 0).mean()), 2) if side.any() else None,
                           "of the rest, backwards": round(float((chi[~side] < 0).mean()), 2)}
            print(label, *rows[label].values(), sep=" | ", flush=True)
        res[pathlib.Path(files.split(",")[0]).stem[:15]] = rows
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    {"fetch": fetch, "judge": judge, "hills": hills, "aside": aside}[sys.argv[1]](*sys.argv[2:])
