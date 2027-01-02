"""LVK's own mass-dependent spin fit (Gaussian + two uniforms, "GTwoU") as a cross-check on ours.

The GWTC-6.0 population release already contains a fit where the share of wrong-way binaries is free to
change with mass. This pulls evenly spaced blocks of its posterior draws over HTTP (the files are 1.7 GB
each) and reports, per mass region: where LVK's own data-driven region edges fall, the share of binaries
with chi_eff < 0, and the share that is clearly wrong-way (chi_eff < -0.1).

Usage: python lvk_gtwou.py OUTDIR [MODEL ...]      e.g. GTwoU_VarCut1 GTwoU_no_GW241110
"""
import json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import fsspec, h5py, numpy as np
from scipy.stats import norm

URL = "https://zenodo.org/api/records/25102420/files/{}.h5/content"
GRIDS = ["xi_G", "xi_U", "mu_chieff_m1", "sigma_chieff_m1", "mass_1_pdf"]
N_BLOCKS, BLOCK = 24, 75                      # 1800 draws, spread evenly through the file


def ranged(url, start, nbytes):
    out = subprocess.run(["curl", "-sfL", "--retry", "4", "-r", f"{start}-{start + nbytes - 1}", url],
                         capture_output=True, check=True, timeout=300).stdout
    if len(out) != nbytes:
        raise IOError(f"short read: {len(out)} of {nbytes}")
    return out


def fetch(model, outdir):
    cache = os.path.join(outdir, model + "_draws.npz")
    if os.path.exists(cache):
        return dict(np.load(cache))
    url = URL.format(model)
    fs = fsspec.filesystem("https", block_size=2**17)
    with fs.open(url, "rb", cache_type="blockcache") as fh, h5py.File(fh, "r") as f:
        h = f["posterior/hyperparameter_samples"]
        names = [str(x) for x in f.attrs["hyperparameters"]]
        todo = {"hyper": (h.id.get_offset(), h.shape)}
        grid = None
        for k in GRIDS:
            d = f["posterior/rates_on_grids"][k]
            todo[k] = (d["rates"].id.get_offset(), d["rates"].shape)
            pos = d["positions"][0]
            if grid is not None and not np.allclose(pos, grid):
                raise ValueError(f"{k} is on another mass grid")
            grid = pos
    n = todo["hyper"][1][0]
    starts = np.linspace(0, n - BLOCK, N_BLOCKS).astype(int)
    jobs = [(k, s) for k in todo for s in starts]

    def job(key_start):
        k, s = key_start
        offset, shape = todo[k]
        row = shape[1] * 8
        return np.frombuffer(ranged(url, offset + s * row, BLOCK * row), "<f8").reshape(BLOCK, shape[1])

    with ThreadPoolExecutor(8) as ex:
        parts = list(ex.map(job, jobs))
    res = {k: np.concatenate([p for (kk, _), p in zip(jobs, parts) if kk == k]) for k in todo}
    hyper = res.pop("hyper")
    res.update({c: hyper[:, names.index(c)] for c in ("chieff_max_pos", "chieff_min_neg")}, mass=grid)
    np.savez_compressed(cache, **res)
    return res


def edges(broad, m, lo, hi):
    """LVK's definition (their fig. 9 script): ends of the last stretch where the broad share is < 0.1."""
    keep = (m >= lo) & (m <= hi)
    x, a, b = m[keep], np.full(len(broad), np.nan), np.full(len(broad), np.nan)
    for i, v in enumerate(broad[:, keep]):
        on = np.r_[False, v < 0.1, False].astype(int)
        s, e = np.where(np.diff(on) == 1)[0], np.where(np.diff(on) == -1)[0] - 1
        if len(s):
            a[i], b[i] = x[s[-1]], x[e[-1]]
    return a, b


def summary(d):
    m, broad, pos = d["mass"], 1 - d["xi_G"], d["xi_U"]
    mu, sig, floor = d["mu_chieff_m1"], d["sigma_chieff_m1"], d["chieff_min_neg"][:, None]
    neg = d["xi_G"] * norm.cdf(0, mu, sig) + broad * (1 - pos)
    clear = d["xi_G"] * norm.cdf(-0.1, mu, sig) + broad * (1 - pos) * np.clip((floor + 0.1) / floor, 0, 1)
    pct = lambda x: [round(float(v), 4) for v in np.nanpercentile(x, [50, 5, 95])]
    _, end_a = edges(broad, m, 3, 18)
    start_c, end_c = edges(broad, m, 15, 50)
    med = [float(np.nanmedian(x)) for x in (end_a, start_c, end_c)]
    out = {"n_draws": int(len(broad)), "region_edges_Msun": {"A|B": pct(end_a), "B|C": pct(start_c), "C|D": pct(end_c)},
           "chieff_min_neg": pct(d["chieff_min_neg"]), "chieff_max_pos": pct(d["chieff_max_pos"]), "windows": {}}
    w = d["mass_1_pdf"] * np.gradient(m)
    sets = {"LVK regions": [3, *med, 200], "our windows": [3, 12, 20, 45, 200]}
    for name, e in sets.items():
        for lo, hi in zip(e[:-1], e[1:]):
            k = (m >= lo) & (m < hi)
            avg = lambda x: (x[:, k] * w[:, k]).sum(1) / w[:, k].sum(1)
            out["windows"][f"{name} {lo:.1f}-{hi:.1f}"] = {
                "broad share": pct(avg(broad)), "wrong-way part of broad": pct(avg(broad * (1 - pos)) / avg(broad)),
                "wrong-way uniform share": pct(avg(broad * (1 - pos))),
                "P(chi_eff<0)": pct(avg(neg)), "P(chi_eff<-0.1)": pct(avg(clear))}
    k = m >= 3
    avg = lambda x: (x[:, k] * w[:, k]).sum(1) / w[:, k].sum(1)
    out["all masses"] = {"P(chi_eff<0)": pct(avg(neg)), "P(chi_eff<-0.1)": pct(avg(clear))}
    return out


def main():
    outdir, models = sys.argv[1], sys.argv[2:] or ["GTwoU_VarCut1"]
    for model in models:
        res = summary(fetch(model, outdir))
        json.dump(res, open(os.path.join(outdir, model + "_summary.json"), "w"), indent=1)
        print("==", model, json.dumps({k: v for k, v in res.items() if k != "windows"}))
        for k, v in res["windows"].items():
            print(f"  {k:28s}", {a: b for a, b in v.items()}, flush=True)


if __name__ == "__main__":
    main()
