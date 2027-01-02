"""Our own search: listen to a stretch of raw recordings and list everything that sounds like two black holes merging.

Nobody tells this script where to look. For every block of recordings in which Hanford and Livingston were both on:
  1. measure the noise, flatten it, and silence very loud bangs;
  2. slide every wave of the bank (bank.py) along both recordings, squeezed into building blocks to save time;
  3. keep moments when the same wave stands out in both detectors within the time light needs to travel between them;
  4. check that each part of the wave is as loud as it should be (a chi-square test, which bangs fail);
  5. do 3 and 4 again with Livingston shifted by seconds. No real merger can line up then, so what is left shows how often
     noise alone fakes a pair. That gives every candidate its false alarm rate. A loud merger still meets shifted noise in the
     other detector 108 times, so once it counts as a find, its second is taken out before the next candidate is judged.
Loudness is a signal-to-noise ratio, "clean loudness" is the same after the penalty from step 4.

Usage: python scan.py BANK.npz OUT_DIR BLOCK [BLOCK ...]     each BLOCK is H_FILE,L_FILE (4096 s from GWOSC, 4096 Hz)
       python scan.py --hide FAKES.csv BANK.npz OUT_DIR BLOCK [BLOCK ...]          the same with the mergers of hide.py added
       python scan.py list OUT_DIR                          rank everything found so far
       python scan.py missed OUT_DIR HIDDEN_DIR FAKES.csv   how many hidden mergers did we find? (HIDDEN_DIR: made with --hide)
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from wave_wall import component_masses, wave                       # before numpy: it limits numpy to one core
import json, pathlib, time
import h5py
import numba
import numpy as np
import scipy.fft as fft
from scipy.signal import get_window

RATE, WINDOW, WAVE, MERGER_AT = 1024, 128, 16, 15                  # samples per second; seconds; where the merger sits in a wave
LOW, TOP = 20.0, 480.0
N, HOP = RATE * WINDOW, WINDOW - WAVE                              # each window gives answers for 112 s of merger times
F = np.arange(0, RATE / 2 + 1 / WAVE, 1 / WAVE)                    # the notes of a 16 s wave
GROUP, LOST = 250, 0.01                                            # waves per group; share of a wave the blocks may miss
BIN, TRAVEL = 8, 2                                                 # samples per time bin (7.8 ms); bins of light travel time
SINGLE, PAIR, CHANCE = 4.0, 7.0, 7.5                               # quietest signal we keep, in one detector, in both, and in both when shifted
SHIFTS = np.arange(1, 109) * RATE // BIN                           # Livingston shifted by 1 to 108 s
BANG = 60.0                                                        # flattened samples louder than this are silenced
FIND = 0.01                                                        # false alarms per day (SEARCH_RULES.md)


ON = (F >= LOW - 1) & (F <= TOP)
SLIDE = np.exp(2j * np.pi * F[ON][:, None] * np.arange(-24, 25) / RATE)                            # moves a wave by up to 23 ms either way


def load(path):
    """Strain at 4096 Hz with nan where the detector was off or flagged, and its start."""
    with h5py.File(path, "r") as h:
        if "quality" in h:
            x = h["strain/Strain"][()].astype(np.float64)
            start = float(h["meta/GPSstart"][()])
            names = [n.decode() for n in h["quality/simple/DQShortnames"][()]]
            mask = h["quality/simple/DQmask"][()]
            good = np.ones(len(mask), bool)
            for flag in ("DATA", "CBC_CAT1", "CBC_CAT2"):
                good &= (mask >> names.index(flag)) & 1 == 1
            x[~np.repeat(good, len(x) // len(mask))] = np.nan
        else:                                                      # files saved with gwpy hold one recording and nothing else
            d = next(iter(h.values()))
            x, start = d[()].astype(np.float64), float(d.attrs["x0"])
    return x, start


def noise(x, seconds=16):
    """Median noise curve (strain per root Hz) at steps of 1/16 Hz."""
    n = seconds * 4096
    w = get_window("hann", n)
    seg = np.array([np.abs(np.fft.rfft((x[i:i + n] - x[i:i + n].mean()) * w)) ** 2 for i in range(0, len(x) - n + 1, n // 2)])
    k = len(seg)
    bias = np.sum((-1.0) ** (np.arange(1, k + 1) + 1) / np.arange(1, k + 1)) if k < 200 else np.log(2)
    return np.sqrt(np.median(seg, 0) / bias * 2 / (4096 * np.sum(w ** 2)))


def flatten(x, asd):
    """Divide out the noise curve and go down to 1024 samples per second. Unit noise gives samples of size about one."""
    n = len(x)
    edge = np.minimum(np.arange(n), np.arange(n)[::-1]) / (8 * 4096)
    s = np.fft.rfft(x * np.sin(np.pi / 2 * edge.clip(0, 1)) ** 2) / 4096
    f = np.fft.rfftfreq(n, 1 / 4096)
    half = np.searchsorted(f, RATE / 2) + 1
    f = f[:half]
    up = np.sin(np.pi / 2 * (f - LOW).clip(0, 1)) ** 2 * (f < TOP)
    y = np.fft.irfft(s[:half] * up / np.interp(f, np.arange(len(asd)) / 16, asd)) * RATE
    scale = np.sqrt(RATE / 2)                                      # one-sided unit noise density has this spread per sample
    bangs = np.flatnonzero(np.abs(y) / scale > BANG)
    quiet = np.ones(len(y))
    for i in bangs[np.r_[True, np.diff(bangs) > RATE // 4]] if len(bangs) else []:
        a, b = max(i - RATE // 2, 0), min(i + RATE, len(y))
        d = np.minimum(np.arange(b - a), np.arange(b - a)[::-1]) / (RATE // 4)
        quiet[a:b] = np.minimum(quiet[a:b], 1 - np.sin(np.pi / 2 * d.clip(0, 1)) ** 2)
    return (y * quiet).astype(np.float32), int(len(bangs) > 0 and np.sum(np.diff(bangs) > RATE // 4) + 1)


class Bank:
    """The waves of the bank as strain, ready to be flattened with the noise of the moment."""

    def __init__(self, path):
        d = np.load(path)
        o = np.argsort(d["mchirp"])
        self.mchirp, self.q, self.chi = (d[k][o] for k in ("mchirp", "q", "chi"))
        self.h = np.array([wave(F[ON], m, q, c, c) for m, q, c in zip(self.mchirp, self.q, self.chi)]).astype(np.complex128)
        self.groups = [slice(a, min(a + GROUP, len(o))) for a in range(0, len(o), GROUP)]

    def flat(self, ids, asd):
        """Flattened waves of unit size, merger at MERGER_AT."""
        f = F[ON]
        up = np.sin(np.pi / 2 * (f - LOW).clip(0, 1)) ** 2 * (f < TOP)
        u = self.h[ids] * up / np.interp(f, np.arange(len(asd)) / 16, asd)
        u /= np.sqrt(4 / WAVE * np.sum(np.abs(u) ** 2, 1, keepdims=True))
        return u * np.exp(-2j * np.pi * f * MERGER_AT)

    def blocks(self, asd):
        """For each group: building blocks as long notes (ready for a 128 s window), and how to mix them."""
        out = []
        for g in self.groups:
            u = self.flat(g, asd).astype(np.complex64)
            val, vec = np.linalg.eigh(u.conj() @ u.T)
            val, vec = val[::-1], vec[:, ::-1]
            r = int(np.searchsorted(np.cumsum(val) / val.sum(), 1 - LOST)) + 1
            b = np.zeros((r, len(F)), np.complex64)
            b[:, ON] = (u.T @ vec[:, :r] / np.sqrt(val[:r])).T
            mix = u @ b[:, ON].conj().T
            short = fft.ifft(np.pad(b, ((0, 0), (0, WAVE * RATE - len(F)))), axis=1)              # 16 s in time
            out.append((fft.fft(short, N, axis=1)[:, :N // 2].conj().astype(np.complex64) * np.float32(4 / WINDOW), mix.conj()))
        return out


@numba.njit(fastmath=True)
def loudest_in_bin(w, steps):
    """Largest power in each run of STEPS values."""
    out = np.empty((w.shape[0], w.shape[1] // steps), np.float32)
    for i in range(out.shape[0]):
        for j in range(out.shape[1]):
            top = 0.0
            for k in range(j * steps, (j + 1) * steps):
                top = max(top, w[i, k].real ** 2 + w[i, k].imag ** 2)
            out[i, j] = top
    return out


def listen(y, i, group):
    """Loudness squared of every wave of a group in every time bin of the 112 s that end this window."""
    b, mix = group
    s = (fft.rfft(y[i:i + N])[:N // 2] / RATE).astype(np.complex64)                              # rising notes only, all below 512 Hz,
    z = fft.ifft(b * s, axis=1)[:, :HOP * RATE // 2] * np.float32(N // 2)                          # so 512 steps per second are enough
    out = np.empty((len(mix), HOP * RATE // BIN), np.float32)
    for a in range(0, len(mix), 50):
        out[a:a + 50] = loudest_in_bin(mix[a:a + 50] @ z, BIN // 2)
    return out


def widen(p):
    """The loudest value within the light travel time."""
    out = p.copy()
    for k in range(1, TRAVEL + 1):
        np.maximum(out[:, k:], p[:, :-k], out=out[:, k:]); np.maximum(out[:, :-k], p[:, k:], out=out[:, :-k])
    return out


def best_per_second(when, power, extra):
    """Keep only the loudest entry of each second."""
    if not len(when):
        return when, power, extra
    o = np.lexsort((-power, when.astype(int)))
    first = np.r_[True, np.diff(when[o].astype(int)) > 0]
    return when[o][first], power[o][first], extra[o][first]


def parts(y, asd, bank, k, t, bands=12):
    """Loudness and chi-square of one wave at one moment (s from the start of y): are all parts of it as loud as they should be?"""
    u = bank.flat([k], asd)[0]
    i = int(round(t * RATE)) - MERGER_AT * RATE
    if i < 0 or i + WAVE * RATE > len(y):
        return 0.0, 99.0
    s = np.fft.rfft(y[i:i + WAVE * RATE])[ON] / RATE
    each = 4 / WAVE * s * u.conj()
    best = int(np.argmax(np.abs(each @ SLIDE)))
    each = each * SLIDE[:, best]
    z = each.sum()
    cuts = np.searchsorted(np.cumsum(np.abs(u) ** 2) * 4 / WAVE, np.arange(1, bands) / bands)
    p = np.array([c.sum() for c in np.split(each, cuts)])
    share = np.array([c.sum() for c in np.split(np.abs(u) ** 2 * 4 / WAVE, cuts)])
    return float(abs(z)), float(np.sum(np.abs(p - share * z) ** 2 / share) / (2 * bands - 2))


def clean(rho, chisq):
    return rho / ((1 + max(chisq, 1.0) ** 3) / 2) ** (1 / 6)


def scan(bank, pair, out, fakes=None):
    t0 = time.time()
    (h, start), (l, start_l) = (load(p) for p in pair.split(","))
    first = max(start, start_l)
    h, l = h[int((first - start) * 4096):], l[int((first - start_l) * 4096):]
    n = min(len(h), len(l)) // 4096
    good = np.isfinite(h[:n * 4096]).reshape(n, -1).all(1) & np.isfinite(l[:n * 4096]).reshape(n, -1).all(1)
    edges = np.flatnonzero(np.diff(np.r_[0, good.astype(int), 0]))
    real, fake, seconds, info = [], [], 0.0, []
    for a, b in edges.reshape(-1, 2):
        if b - a < 256:
            continue
        cuts = {"H": h[a * 4096:b * 4096].copy(), "L": l[a * 4096:b * 4096].copy()}
        curves, span = {d: noise(x) for d, x in cuts.items()}, {}
        if fakes:
            import hide
            hide.add(cuts, first + a, curves, [r for r in hide.read(fakes, start) if first + a + 30 < r["gps"] < first + b - 6])
        for d, x in cuts.items():
            y, bangs = flatten(x, curves[d])
            span[d] = (y, curves[d], bank.blocks(curves[d])); info.append(f"{d} {first + a:.0f}+{b - a} bangs {bangs}")
        found, chance = [], []
        for i in range(0, (b - a - WINDOW) // HOP + 1):
            i = i * HOP * RATE
            at = i / RATE + MERGER_AT                                 # the time of bin 0
            for g, ids in enumerate(bank.groups):
                H, L = (listen(span[d][0], i, span[d][2][g]) for d in "HL")
                L = widen(L)
                k, t = np.nonzero(H > SINGLE ** 2)
                p = H[k, t]
                v = L[k, t]
                ok = (v > SINGLE ** 2) & (p + v > PAIR ** 2)
                found.append(np.stack([at + (t[ok] + 0.5) * BIN / RATE, p[ok] + v[ok], k[ok] + ids.start, 0 * p[ok], p[ok]], 1))
                for s in SHIFTS:
                    v = L[k, (t + s) % L.shape[1]]
                    ok = (v > SINGLE ** 2) & (p + v > CHANCE ** 2)
                    if ok.any():
                        tb = at + (t[ok] + 0.5) * BIN / RATE
                        chance.append(np.stack([tb, p[ok] + v[ok], k[ok] + ids.start, at + ((t[ok] + s) % L.shape[1] + 0.5) * BIN / RATE, np.full(ok.sum(), s)], 1))
        length = ((b - a - WINDOW) // HOP + 1) * HOP
        seconds += length
        found = np.concatenate(found)
        w, p, e = best_per_second(found[:, 0], found[:, 1], found)
        cache = {}

        def judge(d, k, t):
            key = (d, int(k), round(t, 3))
            if key not in cache:
                cache[key] = parts(span[d][0], span[d][1], bank, int(k), t)
            return cache[key]
        for r in e[np.argsort(-p)][:300]:
            (rh, ch), (rl, cl) = judge("H", r[2], r[0]), judge("L", r[2], r[0])
            real.append([first + a + r[0], rh, ch, rl, cl, r[2]])
        if chance:
            chance = np.concatenate(chance)
            for s in np.unique(chance[:, 4]):
                c = chance[chance[:, 4] == s]
                w, p, e = best_per_second(c[:, 0], c[:, 1], c)
                for r in e:
                    (rh, ch), (rl, cl) = judge("H", r[2], r[0]), judge("L", r[2], r[3])
                    fake.append([rh, ch, rl, cl, r[2], first + a + r[0], first + a + r[3]])
        print(f"{first + a:.0f} + {b - a} s: {len(e)} moments, {time.time() - t0:.0f} s", flush=True)
    name = f"{int(first)}"
    np.savez_compressed(pathlib.Path(out, name + ".npz"), real=np.array(real).reshape(-1, 6), fake=np.array(fake).reshape(-1, 7), seconds=seconds,
                        mchirp=bank.mchirp, q=bank.q, chi=bank.chi)
    print(name, f"{seconds:.0f} s searched, {len(real)} moments, {len(fake)} from shifted time,", "; ".join(info), f"{time.time() - t0:.0f} s", flush=True)


def loudest(folder):
    """What a folder of scans holds: candidates (the loudest first, one per second), chance pairs from shifted time (clean loudness, time in
    Hanford, time in Livingston; the quietest first), seconds searched."""
    R, B, T = [], [np.empty((0, 3))], 0.0
    for f in sorted(pathlib.Path(folder).glob("[0-9]*.npz")):
        d = np.load(f)
        T += float(d["seconds"])
        for r in d["real"]:
            k = int(r[5])
            R.append((np.hypot(clean(r[1], r[2]), clean(r[3], r[4])), *r[:5], d["mchirp"][k], d["q"][k], d["chi"][k]))
        B.append(np.array([(np.hypot(clean(r[0], r[1]), clean(r[2], r[3])), r[5], r[6]) for r in d["fake"]]).reshape(-1, 3))
    once = {}
    for r in sorted(R, reverse=True):
        t = int(r[1])
        if not any(abs(r[1] - once[k][1]) <= 1 for k in (t - 1, t, t + 1) if k in once):
            once[t] = r
    B = np.concatenate(B)
    return [*once.values()], B[np.argsort(B[:, 0])], T


def without(B, t):
    """The chance pairs that have nothing to do with the second around a merger."""
    return B[(np.abs(B[:, 1] - t) > 1) & (np.abs(B[:, 2] - t) > 1)]


def noise_alone(folder):
    """The chance pairs that are left once all finds are taken out, and the seconds searched."""
    _, B, T = loudest(folder)
    for x in json.load(open(pathlib.Path(folder, "candidates.json"))):
        if x["per_day"] < FIND:
            B = without(B, x["gps"])
    return B, T


def rank(out, back=None):
    """All candidates with the rate at which noise alone makes something as loud (BACK: take the noise from this folder, without its finds)."""
    R, B, T = loudest(out)
    if back:
        B, T = noise_alone(back)
    lived, rows = T * len(SHIFTS), []
    print(f"{T / 86400:.2f} days searched, {lived / 86400:.0f} days of shifted time, {len(B)} chance pairs")
    for r in R:
        louder = len(B) - np.searchsorted(B[:, 0], r[0])
        rows.append(dict(clean=round(float(r[0]), 2), per_day=float(f"{max(louder, 1) / lived * 86400:.3g}"), limit=bool(louder == 0), gps=round(float(r[1]), 3),
                         **{k: round(float(x), 2) for k, x in zip(("H", "H_chi2", "L", "L_chi2", "mchirp", "q", "chi"), r[2:])}))
        if rows[-1]["per_day"] < FIND and not back:
            B = without(B, r[1])
    json.dump(rows, open(pathlib.Path(out, "candidates.json"), "w"), indent=0)
    return rows


def show(rows):
    print("clean loudness | false alarms per day | GPS | Hanford (chi2) | Livingston (chi2) | chirp mass q chi")
    for x in rows:
        print(f"{x['clean']:6.2f} | {'<' if x['limit'] else ' '}{x['per_day']:9.3g} | {x['gps']:.2f} | {x['H']:5.2f} ({x['H_chi2']:.2f}) | {x['L']:5.2f} ({x['L_chi2']:.2f}) | {x['mchirp']} {x['q']} {x['chi']}")


def missed(out, hidden, fakes):
    """Which hidden mergers became a find (less than one false alarm in 100 days)?"""
    import csv
    rows, table = rank(hidden, back=out), []
    for r in csv.DictReader(open(fakes)):
        near = [x for x in rows if abs(x["gps"] - float(r["gps"])) < 0.3]
        best = near[0] if near else None
        table.append(dict(gps=r["gps"], loudness=r["loudness"], chi_eff=r["chi_eff"], mchirp=r["mchirp"], heard=round(best["clean"], 2) if best else 0,
                          per_day=best["per_day"] if best else "", chi_found=best["chi"] if best else "", mchirp_found=best["mchirp"] if best else "",
                          find=bool(best and best["per_day"] < FIND), maybe=bool(best and best["per_day"] < 0.25)))
    with open(pathlib.Path(hidden, "missed.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, table[0].keys(), lineterminator="\n"); w.writeheader(); w.writerows(table)
    for name, ok in (("clearly backwards", lambda c: c < -0.1), ("the others", lambda c: c >= -0.1)):
        for lo, hi in ((7, 8.5), (8.5, 10), (10, 12), (12, 14)):
            t = [x for x in table if ok(float(x["chi_eff"])) and lo <= float(x["loudness"]) < hi]
            print(f"{name}, loudness {lo} to {hi}: {sum(x['find'] for x in t)} finds, {sum(x['maybe'] for x in t)} finds and maybes, of {len(t)}")


if __name__ == "__main__":
    if sys.argv[1] == "list":
        show(rank(sys.argv[2])[:25])
    elif sys.argv[1] == "missed":
        missed(*sys.argv[2:5])
    else:
        rest = sys.argv[1:]
        fakes = rest[1] if rest[0] == "--hide" else None
        bank_file, folder, *blocks = rest[2:] if fakes else rest
        bank = Bank(bank_file)
        pathlib.Path(folder).mkdir(parents=True, exist_ok=True)
        for pair in blocks:
            scan(bank, pair, folder, fakes)
