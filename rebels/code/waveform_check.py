"""Does each candidate stay 'wrong-way' under every waveform model LVK ran?
Usage: python waveform_check.py ALLWF_DIR OUT_CSV"""
import glob, os, sys
import numpy as np
rows = []
for fn in sorted(glob.glob(os.path.join(sys.argv[1], "*_allwf.npz"))):
    ev = os.path.basename(fn).replace("_allwf.npz", "")
    d = np.load(fn)
    for lab in sorted({k.split("|")[0] for k in d.files}):
        if f"{lab}|chi_eff" not in d.files:
            continue
        x = d[f"{lab}|chi_eff"]
        ct1 = d.get(f"{lab}|cos_tilt_1")
        p = np.mean(x < 0)
        rows.append(dict(event=ev, analysis=lab, n=len(x), chi_eff_med=np.median(x),
                         lo90=np.quantile(x, .05), hi90=np.quantile(x, .95), p_neg=p,
                         bf_neg=p / max(1 - p, 0.5 / len(x)), p_lt_m01=np.mean(x < -0.1),
                         p_tilt1_gt90=np.mean(ct1 < 0) if ct1 is not None else np.nan,
                         chi_p_med=np.median(d[f"{lab}|chi_p"]) if f"{lab}|chi_p" in d.files else np.nan))
keys = list(rows[0])
with open(sys.argv[2], "w") as fh:
    fh.write(",".join(keys) + "\n")
    for r in rows:
        fh.write(",".join(f"{r[k]:.4g}" if isinstance(r[k], (float, np.floating)) else str(r[k]) for k in keys) + "\n")
