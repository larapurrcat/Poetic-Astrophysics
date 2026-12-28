"""Our own spin measurement, from the raw recordings and without LVK's results.

Uses cogwheel (Roulet and others, arXiv 2207.03508 and 2404.02435), a program written outside LVK. We measure the noise
ourselves from 4096 s of public strain around the event, compare the recording with computed waves (IMRPhenomXPHM: two
black holes, precession, higher notes) and let nautilus map which binaries fit. Same starting assumptions as LVK: every
mass equally likely as seen on Earth, every spin size up to 1 equally likely, spin directions and sky position random, and
equally many mergers everywhere in an expanding universe (distances.py).

The wobble of the orbit is computed with LVK's own recipe (320, SpinTaylor). At the end every sample is weighed again
with a second, simpler recipe (102), to see whether the answer depends on the choice.

Practice run (--inject): hides a computed wave with a known answer in the same recording, OFFSET seconds away from the
real event, and measures that instead. The program is not told the answer.

Usage: python measure.py RAW_DIR EVENT GPS CHIRP_MASS OUT_DIR [--fmin H,L,V] [--dets HLV] [--mute LOW,HIGH] [--filter 16] [--live N]
                         [--strict] [--net ENOUGH [--most N]] [--inject TRUTH.json --offset SECONDS] [--seed N]
--net uses our second method (rounds.py) in place of nautilus and stops when the answer is worth ENOUGH independent samples.
RAW_DIR/EVENT holds H_EVENT.hdf5, L_EVENT.hdf5 and, if Virgo was on, V_EVENT.hdf5 (cogwheel's data.download_timeseries).
CHIRP_MASS (suns, as seen on Earth) only tells the search where to start. Needs: pip install cogwheel-pe.
Writes OUT_DIR/samples.npz (weights: our answer, weights_simple: with the simpler recipe, weights_flat: in a universe that stands still) and
OUT_DIR/result.json.
"""
import argparse, json, logging, os, pathlib, time, warnings
os.environ.setdefault("LAL_DEBUG_LEVEL", "0")
os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(k, "1")
warnings.filterwarnings("ignore")
logging.disable(logging.WARNING)
import numpy as np
import pandas as pd
from cogwheel import data, posterior, sampling, waveform
import quick_table
from distances import expanding

quick_table.install()                    # reads cogwheel's distance table faster, with the same answers
RECIPE = "SimInspiralWaveformParamsInsertPhenomXPrecVersion"
LVK, SIMPLE = ((RECIPE, 320),), ((RECIPE, 102),)
HOPELESS = 12.0                          # samples that fit this much worse (ln likelihood) than the best get a rough answer only
N_AGAIN = 2000                           # samples that are weighed again with the simpler recipe
NEARBY, BANG, RUMBLE = 2.0, 20.0, 3.0    # within 2 s of the merger: a sample 20 times louder than the usual noise is a bang, a band of notes with 3 times the usual energy
BANDS = ((20, 30), (30, 40), (40, 60), (60, 120), (120, 300))    # (Hz) is a rumble. A detector with a bang, or a rumble above 60 Hz, is left out. Otherwise it starts above the rumble
HEAVY, LOW_NOTE = 16.0, 20.0             # above this chirp mass (suns) the spins are described at the moment the pair sings this note (Hz), as LVK does


def one_note_lower(f, par, approximant, modes, lal_dic=None):
    """LVK's recipe wants its reference note to be at least twice the lowest note we ask for. If it is not, ask for one lower note and leave that out.
    Overtones with the same m are only ever added up, so we ask for them together: the same wave with less work."""
    low, out = par["f_ref"] < 2 * f[0], {}
    ask = np.r_[par["f_ref"] / 2, f] if low else f
    for m in dict.fromkeys(m for _, m in modes):
        first, *others = [mode for mode in modes if mode[1] == m]
        out[first] = waveform.compute_hplus_hcross(ask, par, approximant, [first, *others], lal_dic)[:, int(low):]
        out.update({mode: np.zeros_like(out[first]) for mode in others})
    return {mode: out[mode] for mode in modes}


waveform.APPROXIMANTS["IMRPhenomXPHM"] = waveform.APPROXIMANTS["IMRPhenomXPHM"]._replace(hplus_hcross_by_mode_func=one_note_lower)


def load(raw, event, gps, dets="HLV", fmin="20,20,20", mute=None, whiten=32):
    files = [f for f in sorted(pathlib.Path(raw, event).glob(f"?_{event}.hdf5")) if f.name[0] in dets]
    dets = "".join(f.name[0] for f in files)
    low = [dict(zip("HLV", map(float, fmin.split(","))))[d] for d in dets]
    ev = data.EventData.from_timeseries(files, event, dets, gps, t_before=32 - whiten / 2, t_after=32 - whiten / 2, wht_filter_duration=whiten, fmin=low, fmax=1024.0)
    if mute:
        lo, hi = map(float, mute.split(","))
        ev.wht_filter[:, (ev.frequencies >= lo) & (ev.frequencies < hi)] = 0
        ev._set_strain(ev.strain)
    return ev, dets, low


def quiet_ones(ev, dets, low):
    """Which detectors to use, each from which note (Hz), the loudest sample of each close to the merger, and the energy there in each band of notes (1 = the usual noise)."""
    x = ev.get_whitened_td(ev.strain)[:, np.abs(ev.times - ev.tcoarse) < NEARBY]
    window, f = np.hanning(x.shape[1]), np.fft.rfftfreq(x.shape[1], ev.times[1] - ev.times[0])
    loudest, use, energies = np.abs(x).max(1), {}, {}
    for d, lo, loud, e in zip(dets, low, loudest, np.abs(np.fft.rfft(x * window)) ** 2 / (window ** 2).sum()):
        energies[d] = {b: round(float(e[(f > max(a, lo + 1)) & (f < b)].mean()), 1) for a, b in BANDS if b > lo + 1}
        floor = max([lo] + [float(b) for b, level in energies[d].items() if level > RUMBLE])
        if loud < BANG and floor <= 60:
            use[d] = floor
    return use or dict(zip(dets, low)), {d: round(float(v), 1) for d, v in zip(dets, loudest)}, {d: max(v.values()) for d, v in energies.items()}


def hide(ev, truth):
    """Add a computed wave to the recording. Returns its loudness in our detectors (signal-to-noise ratio)."""
    make = waveform.WaveformGenerator.from_event_data(ev, "IMRPhenomXPHM", lalsimulation_commands=LVK)
    h = np.zeros_like(ev.strain)
    h[:, ev.fslice] = make.get_strain_at_detectors(ev.frequencies[ev.fslice], {**truth, "t_geocenter": 0.0})
    ev._set_strain(ev.strain + h)
    return float(np.sqrt(4 * ev.df * np.sum(np.abs(h * ev.wht_filter) ** 2)))


def set_up(ev, mchirp):
    # cogwheel describes the spins at the average note of the signal. A heavy pair has all but merged by then, and LVK's recipe cannot follow it there
    note = {"f_ref": LOW_NOTE} if mchirp > HEAVY else {}
    post = posterior.Posterior.from_event(ev, mchirp, "IMRPhenomXPHM", "IntrinsicLVCPrior", prior_kwargs={"q_min": 1 / 20},
                                          likelihood_kwargs={"dlnl_marginalized_threshold": HOPELESS}, ref_wf_finder_kwargs=note)
    like = post.likelihood
    like.waveform_generator.lalsimulation_commands = LVK
    exact, like.gave_up = like.lnlike_and_metadata, 0

    def forgiving(par):                  # LVK's recipe cannot follow a few extreme binaries. LVK drops them, and so do we
        try:
            return exact(par)
        except RuntimeError:
            like.gave_up += 1
            return -np.inf, None
    like.lnlike_and_metadata = forgiving
    return post


def simple_weights(post, s, w, rng):
    """Draw equal-weight samples of our answer and weigh them again with the simpler recipe."""
    i = np.searchsorted(np.cumsum(w), (np.arange(N_AGAIN) + rng.random()) / N_AGAIN).clip(0, len(w) - 1)
    i, times = np.unique(i, return_counts=True)
    post.likelihood.waveform_generator.lalsimulation_commands = SIMPLE
    lnl = np.array([post.likelihood.lnlike_and_metadata(par)[0] for par in s.iloc[i][post.prior.standard_params].to_dict("records")])
    d = lnl - s["lnl_marginalized"].to_numpy()[i]
    out = np.zeros(len(w))
    out[i] = times * np.exp(d - d.max())
    return out / out.sum()


def follow_nose(post, out, a):
    """Our first method: nautilus follows its nose towards the best fits."""
    run = sampling.Nautilus(post, run_kwargs={"n_live": a.live, "verbose": False, "seed": a.seed, "n_eff": 8 * a.live, "discard_exploration": a.strict})
    begun = sorted(out.rglob("checkpoint.hdf5"))                        # a run that was cut off goes on where it stopped
    run.to_json(begun[0].parent if begun else run.get_rundir(out), overwrite=True)
    run._run()                                    # run.run() without its profiler, which slows everything down
    s = run.load_samples()
    s = s[s["weights"] > 1e-7 * s["weights"].max()].reset_index(drop=True)
    return s, (s["weights"] / s["weights"].sum()).to_numpy(), int(run.sampler.n_like) * 2, float(run.load_evidence()["log_ev"])


def cast_net(post, ev, low, a):
    """Our second method: rounds.py tries binaries everywhere."""
    from rounds import Net
    noise = 1 / np.sqrt(np.maximum((ev.wht_filter ** 2).sum(0), 1e-60))     # one noise curve for all detectors together
    loud = np.sqrt(2 * max(post.likelihood._max_lnl_marginalized + 12, 20))
    net = Net(post, lambda f: np.interp(f, ev.frequencies, noise), min(low), loud, np.random.default_rng(a.seed))
    x, w, keep, found, evidence, tried = net.run(a.net, a.most, lambda text: print(text, flush=True))
    s = pd.DataFrame(found)
    s["mchirp"], s["lnl_marginalized"] = np.exp(x["lnm"][keep]), x["lnl"][keep]
    print(f"left out: {1 - w[keep].sum() / w.sum():.4f} of the answer (hopeless fits)", flush=True)
    return s, w[keep] / w[keep].sum(), tried, evidence


def effective(s):
    return (s["m1"] * s["s1z"] + s["m2"] * s["s2z"]) / (s["m1"] + s["m2"])


def summary(chi, q, w):
    w = w / w.sum()

    def spread(x):
        o = np.argsort(x)
        return [round(float(np.interp(p, np.cumsum(w[o]), x[o])), 3) for p in (0.05, 0.5, 0.95)]
    even = q > 0.3
    return {"chi_eff 5, 50, 95%": spread(chi), "q 5, 50, 95%": spread(q),
            "backwards at all": round(float(w[chi < 0].sum()), 4), "clearly backwards": round(float(w[chi < -0.1].sum()), 4),
            "clearly backwards if q > 0.3": round(float(w[(chi < -0.1) & even].sum() / w[even].sum()), 4),
            "q < 0.3": round(float(w[~even].sum()), 4), "independent samples": int(1 / np.sum(w ** 2)),
            "error of backwards at all, clearly backwards": [round(float(np.sqrt(np.sum(w ** 2 * ((chi < c) - w[chi < c].sum()) ** 2))), 4) for c in (0, -0.1)]}


def main():
    a = argparse.ArgumentParser()
    for name in ("raw", "event", "gps", "mchirp", "out"):
        a.add_argument(name, type=float if name in ("gps", "mchirp") else str)
    a.add_argument("--fmin", default="20,20,20"); a.add_argument("--dets", default="HLV"); a.add_argument("--mute")
    a.add_argument("--live", type=int, default=500); a.add_argument("--strict", action="store_true")
    a.add_argument("--filter", type=int, default=32)      # seconds. If a detector goes off soon after the merger, its recording is faded out over half of this
    a.add_argument("--net", type=int, default=0); a.add_argument("--most", type=int, default=30000)
    a.add_argument("--inject"); a.add_argument("--offset", type=float, default=0.0); a.add_argument("--seed", type=int, default=1)
    a = a.parse_args()
    out, t0 = pathlib.Path(a.out), time.time()
    out.mkdir(parents=True, exist_ok=True)
    np.random.seed(a.seed)
    ev, dets, low = load(a.raw, a.event, a.gps + a.offset, a.dets, a.fmin, a.mute, a.filter)
    use, loudest, rumble = quiet_ones(ev, dets, low)
    if use != dict(zip(dets, low)):
        print("detectors we use, from which note:", use, "because of a bang or a rumble:", loudest, rumble, flush=True)
        ev, dets, low = load(a.raw, a.event, a.gps + a.offset, "".join(use), ",".join(str(use.get(d, 20)) for d in "HLV"), a.mute, a.filter)
    truth = json.load(open(a.inject)) if a.inject else None
    loud = hide(ev, truth) if truth else None
    post = set_up(ev, a.mchirp)
    s, w, tried, evidence = cast_net(post, ev, low, a) if a.net else follow_nose(post, out, a)
    gave_up = post.likelihood.gave_up
    simple = simple_weights(post, s, w, np.random.default_rng(a.seed))
    chi, q, far = effective(s).to_numpy(), (s["m2"] / s["m1"]).to_numpy(), s["d_luminosity"].to_numpy()
    flat, w, simple = w, expanding(w, far), expanding(simple, far)
    np.savez_compressed(out / "samples.npz", weights=w, weights_simple=simple, weights_flat=flat, chi_eff=chi, q=q,
                        **{k: s[k].to_numpy() for k in s.columns if k != "weights" and s[k].dtype.kind in "fiu"})
    res = {"event": a.event, "detectors": dets, "loudest sample nearby (1 = usual noise)": loudest, "energy in the noisiest band nearby (1 = usual)": rumble, "lowest note (Hz)": low, "muted": a.mute, **({"method": "net"} if a.net else {"method": "nautilus", "live points": a.live}),
           **summary(chi, q, w), "with the simpler recipe": summary(chi, q, simple), "in a universe that stands still": summary(chi, q, flat),
           "ln evidence": round(evidence, 2), "best fit (ln likelihood)": round(float(s["lnl"].max()), 1), "spins described at (Hz)": round(float(s["f_ref"].iloc[0]), 1),
           "waves tried": tried, "waves the recipe could not follow": gave_up, "minutes": round((time.time() - t0) / 60, 1)}
    if truth:
        c = float(effective(truth))
        res.update({"offset": a.offset, "loudness": round(loud, 2), "true chi_eff": round(c, 3), "true q": round(truth["m2"] / truth["m1"], 3),
                    "share of answer below the truth": round(float(w[chi < c].sum()), 3),
                    "share of answer below the truth, simpler recipe": round(float(simple[chi < c].sum()), 3)})
    json.dump(res, open(out / "result.json", "w"), indent=1)
    print(json.dumps(res), flush=True)


if __name__ == "__main__":
    main()
