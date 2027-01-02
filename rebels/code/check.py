"""Every headline number, recomputed in a second from small text files. Needs numpy and nothing else, no downloads.

  python check.py FOLDER                                   print the numbers
  python check.py --make RESULTS_DIR FINAL_RUNS FOLDER     how FOLDER was filled (needs the full results and LVK's crowd file)

What is in FOLDER, and which of our scripts made it:
  catalogue.csv     297 published mergers: masses, and how likely each spin value is given the recording (census.py)
  prior.csv         the spins LVK's analysis starts from, for each mass ratio (census.py)
  crowd.csv         LVK's own crowd of mergers, as our detectors would hear it (census.py, pdet_chi.py)
  measured.csv      our own measurements of the seven: how much of each answer lies in each slice of spin (measure.py)
  false_alarms.csv  GW241110 and 1,000 ordinary mergers hidden in the same recording (false_alarm_test.py)
  practice.csv      20 fake mergers with known spins, measured with our first and our second method (practice.py)
  known.csv         29 faint mergers with published spins, measured by us (faint/judge.py)
  faint.csv         the 82 half-heard signals, 50 fakes and 40 noise signals (faint/judge.py)
  suspects.csv      the closer look at the ones that made our list, if there are any (faint/judge.py)
  witness.csv       does the second detector make the case for a merger stronger? (faint/judge.py)
  hidden.csv        200 fake mergers hidden in the recordings that our own search listened to (search/hide.py)
  seven.csv         the same search on the 68 minutes around each of the seven (search/compare.py)
  scorecard.csv     every test for the seven, side by side (scorecard.py)
  bet.json          what LVK's two crowd models expect from the next mergers (bet.py)
"""
import csv, json, os, sys
import numpy as np

CHI = np.round(np.linspace(-1, 1, 201), 2)
CATALOGUES = 4000


def read(folder, name):
    return list(csv.DictReader(open(os.path.join(folder, name), encoding="utf8")))


def numbers(rows, key):
    return np.array([float(r[key]) for r in rows])


def whole(percent):
    return int(percent + 0.5)


def cut(back, clearly):
    """What puts a merger on our list: more than 10 to 1 for a spin below zero, and better than even for below -0.1."""
    return (back > 10 / 11) & (clearly > 0.5)


def seven(folder):
    rows = read(folder, "catalogue.csv")
    ours = cut(numbers(rows, "backwards"), numbers(rows, "clearly"))
    print(f"{ours.sum()} of {len(rows)} published mergers lean clearly backwards:", ", ".join(r["event"][:8] for r, o in zip(rows, ours) if o))
    return rows


def measured(folder):
    rows = read(folder, "measured.csv")
    edge = numbers(rows, "chi_eff up to")
    print("Our own measurements from the raw recordings:")
    for event in [k for k in rows[0] if k.startswith("GW")]:
        share = numbers(rows, event)
        below = np.cumsum(share) / share.sum()
        print(f"  {event}: chi_eff %.2f (%.2f to %.2f)," % tuple(np.interp([0.5, 0.05, 0.95], below, edge)),
              f"backwards {np.interp(0, edge, below):.1%}, clearly backwards {np.interp(-0.1, edge, below):.1%}")


def practice(folder):
    rows = read(folder, "practice.csv")
    for method in ("first", "second"):
        r = [x for x in rows if x["method"] == method]
        inside = (numbers(r, "low") < numbers(r, "true")) & (numbers(r, "true") < numbers(r, "high"))
        fresh = np.array([x["used to build the second method"] == "no" for x in r])
        print(f"Practice, {method} method: the true spin is inside our 90% range for {inside.sum()} of {len(r)} fakes" +
              (f" ({inside[fresh].sum()} of {fresh.sum()} without the five we used to build this method)" if method == "second" else ""))


def false_alarms(folder):
    rows = read(folder, "false_alarms.csv")
    edge, hidden = numbers(rows, "edge"), np.array([r["who"] == "hidden" for r in rows])
    print(f"False alarm test: {np.sum(edge[hidden] >= edge[~hidden][0])} of {hidden.sum()} ordinary mergers look as backwards as GW241110")


def lottery(folder, rows, event="GW241110_124123"):
    """A sky in which no pair spins backwards. How strong does the strongest case look there, just by luck?"""
    rng = np.random.default_rng(1)
    prior, crowd = read(folder, "prior.csv"), read(folder, "crowd.csv")
    table = lambda rows: np.array([[float(r["%.2f" % c]) for c in CHI] for r in rows])
    q, P, m, C = numbers(prior, "q"), table(prior), numbers(crowd, "m1"), table(crowd) * (CHI >= 0)
    best, faked = np.full(CATALOGUES, -9.0), np.zeros(CATALOGUES, int)
    step = np.arange(-200, 201)
    place = np.arange(201)[None] - step[:, None]
    inside = (place >= 0) & (place <= 200)
    for r, L in zip(rows, table(rows)):
        # if noise had shifted this merger's answer by some steps, how backwards would it look?
        shifted = np.where(inside, L[np.clip(place, 0, 200)], 0) * P[np.abs(q - float(r["q"])).argmin()]
        total = np.maximum(shifted.sum(1), 1e-300)
        back, clearly = shifted[:, CHI < 0].sum(1) / total, shifted[:, CHI < -0.1].sum(1) / total
        odds = np.log(np.maximum(back, 1e-9) / np.maximum(1 - back, 1e-9))
        middle = (L @ CHI) / L.sum()
        error = np.sqrt(L @ (CHI - middle) ** 2 / L.sum())
        if r["event"] == event:
            ours = odds[200]
        p = C[np.abs(m - float(r["m1"])).argmin()]
        truth = np.abs(rng.choice(CHI, CATALOGUES, p=p / p.sum()) + rng.uniform(-0.005, 0.005, CATALOGUES))
        k = np.clip(np.round((truth + rng.normal(0, error, CATALOGUES) - middle) / 0.01), -200, 200).astype(int) + 200
        best = np.maximum(best, np.where(clearly[k] > 0.5, odds[k], -9))
        faked += cut(back[k], clearly[k])
    print(f"Luck: in {CATALOGUES} made-up catalogues without a single backwards pair, {faked.mean():.1f} mergers make our list on average, "
          f"and in {np.mean(best >= ours):.0%} of them the strongest looks at least as strong as {event[:8]}")


def faint(folder):
    rows = read(folder, "known.csv")
    near = [(float(r["LVK low"]) + float(r["LVK middle"])) / 2 <= float(r["our middle"]) <= (float(r["LVK middle"]) + float(r["LVK high"])) / 2 for r in rows]
    print(f"Faint mergers with published spins: ours lands in the inner half of LVK's range for {sum(near)} of {len(near)}")
    rows = read(folder, "faint.csv")
    for kind, words in (("signal", "half-heard signals"), ("noise", "noise signals"), ("fake", "fakes")):
        r = [x for x in rows if x["kind"] == kind]
        listed = cut(numbers(r, "backwards"), numbers(r, "clearly"))
        print(f"{listed.sum()} of {len(r)} {words} make our list" + (": " + ", ".join(x["name"][:8] for x, s in zip(r, listed) if s) if kind == "signal" and listed.any() else ""))
        if kind == "fake":
            inside = (numbers(r, "fair low") < numbers(r, "true")) & (numbers(r, "true") < numbers(r, "fair high"))
            print(f"Their true spin is inside our 90% range for {inside.sum()} of {len(r)}")
    rows = read(folder, "suspects.csv") if os.path.exists(os.path.join(folder, "suspects.csv")) else []
    for name in dict.fromkeys(r["name"] for r in rows):
        print(f"A closer look at {name[:8]}, clearly backwards:", ", ".join(f"{r['test']} {float(r['clearly']):.0%}" for r in rows if r["name"] == name))


def witness(folder):
    gain = {}
    for r in read(folder, "witness.csv"):
        both, *alone = (float(v) for k, v in r.items() if k.startswith("ln evidence"))
        gain.setdefault(r["kind"], {})[r["name"][:8]] = float(np.exp(both - max(alone)))
    say = lambda x: f"{x:.1g}" if x < 1 else f"{float(f'{x:.2g}'):,.0f}" if x < 1e9 else f"10^{np.log10(x):.0f}"
    print("Two witnesses, how many times more likely a merger is with both LIGO detectors than with the better one alone:",
          "; ".join(f"{kind.replace('_', ' ')} {', '.join(g)} {say(min(g.values()))}" + (f" to {say(max(g.values()))}" if len(g) > 1 else "") for kind, g in gain.items()))


def own_search(folder):
    r = read(folder, "hidden.csv")
    loud, true, heard = numbers(r, "loudness"), numbers(r, "chi_eff"), np.array([x["find"] == "True" or x["maybe"] == "True" for x in r])
    part = lambda who: f"{heard[who].sum()} of {who.sum()}"
    print(f"Our own search hears {part(loud > 10)} hidden mergers above a loudness of 10 and {part(loud <= 10)} below; {part(true < -0.1)} backwards ones and {part(true >= -0.1)} others")
    r = read(folder, "seven.csv")
    print(f"It hears {sum(x['kind'] in ('find', 'maybe') for x in r)} of the seven without a hint, {sum(x['place_in_its_recording'] == '1' for x in r)} as the loudest thing in the recording; "
          f"noise makes something that loud less than once in 100 days for {sum(x['kind'] == 'find' for x in r)}")


def scorecard(folder):
    print("Clearly backwards, %:      LVK's data | ours | other waveforms, muted notes | LVK's two crowds | grade")
    for r in read(folder, "scorecard.csv"):
        f = {k: float(v) for k, v in r.items() if k.startswith("clearly") and v}
        tests = [f["clearly_" + k] for k in ("waveforms_min", "waveforms_max", "muted_min", "muted_max")]
        print(f"  {r['event'][:8]} ({r['m1_suns']} + {r['m2_suns']} suns)".ljust(28), f"{whole(f['clearly_own_data'])} | {whole(f['clearly_our_measurement'])} | {whole(min(tests))}-{whole(max(tests))} |",
              f"{whole(f['clearly_lvk_ChiEffMixture'])}, {whole(f['clearly_lvk_GTwoU'])} | {r['grade']}")


def bet(folder):
    b = json.load(open(os.path.join(folder, "bet.json")))["clearly backwards among the next 150 heard"]
    print("The bet, clearly backwards pairs among the next 150 mergers of 20 to 45 suns:", " or ".join("%.0f (%.0f to %.0f)" % tuple(b[k]) for k in ("lvk_a", "lvk_b")))


def main(folder):
    rows = seven(folder)
    measured(folder)
    practice(folder)
    false_alarms(folder)
    lottery(folder, rows)
    faint(folder)
    witness(folder)
    own_search(folder)
    scorecard(folder)
    bet(folder)


if __name__ == "__main__":
    if sys.argv[1] == "--make":
        from make_small import make
        make(*sys.argv[2:5])
    else:
        main(sys.argv[1])
