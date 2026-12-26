# Listening for faint second copies

If a galaxy sits in the way, one merger can reach us twice. The second copy can be too faint for LVK's main catalog
and still sit in their public lists of half-heard signals: 7,081 signals from 2019 to 2025, all with fewer than two false
alarms per day. We search those lists for second copies of the mergers whose twin we could hope to prove
([VETTING.md](VETTING.md), "Which twins could be proven?"). Many of them are loners.

**Status: the rules are written. No signal near one of these mergers has been compared with it yet.**

## Rules, written before looking

| step | what we do |
|---|---|
| Targets | The 62 mergers from O3a to O4c for which a perfect, equally loud twin one day later would beat odds of 1 to 100 (`data/vetting/provable_twins.csv`). Three more from O1 and O2 have no public list of this kind |
| Signals | Every candidate in LVK's lists that is not one of the 350 mergers with published parameters, within 100 days before or after the target: 60,827 comparisons |
| Match | A copy must be the same wave. LVK's posterior samples of the target predict it completely, except for arrival time, loudness and a turn of 0 or 1/4 cycle. We compare this prediction with the public recordings of Hanford, Livingston and Virgo around the signal. match = ln(evidence for a copy, against noise) - (signal-to-noise of the best template of any kind)<sup>2</sup> / 2 |
| Odds | (real copies per day that look like this) / (listed signals per day that look like this). The first comes from simulated galaxy lenses and LVK's population model. The second comes from the lists themselves: signals more than 100 days from the target cannot be its copies, so they show what luck does. Both count how loud the signal is and how many detectors heard it |
| Luck | 1,000 mock searches in which every signal near a target is swapped for a random one from another time, heard by as many detectors |
| Left out | Signals we cannot judge: our best template finds a signal-to-noise ratio below 5.5, or more than 3 above LVK's own (a disturbed recording). Their number is reported |

**Verdict**

- odds better than 1 to 1: strong candidate, ask specialists to look
- between 1 to 1 and 1 to 100, and better than the best pair of 95% of the mock searches (1 to 23, see below): a lead,
  test it with a full joint analysis of both recordings
- anything else: no copy found

The search is only for these 62 targets. Whatever we try with other mergers is exploratory and will be marked as such.

## What we knew when writing the rules

The tools were built and tuned with planted copies and with signals more than 100 days away from a target. We knew the
time and loudness of every signal, but had not compared any signal with a target near it.

**How alike luck sounds.** We ran 176,198 comparisons with signals from other times. Take signals with a signal-to-noise
ratio of 7.5 to 10. A match better than -12 is reached by 82% of planted copies, by 1.2% of chance signals around heavy
mergers (chirp mass above 35 solar masses) and by 0.04% around light ones (below 20). Heavy mergers are short thumps
that noise can imitate. Light ones are long songs that it cannot. Signals heard by one detector fool us most: 8.5%,
against 0.4% for two or three detectors.

**What luck gives.** In 1,000 mock searches the best pair typically reaches odds of 1 to 187. In 5% of them it beats
1 to 23, so that is the limit for a lead.

**What a real faint copy would give.** This time we checked first whether a real copy could pass. We planted 992 copies in
real noise, with the time gaps, loudness and turns that galaxy lenses make and a signal-to-noise ratio of 7.5 to 10. Their
typical odds are 1 to 200. 27% would pass as a lead and 6% would beat even odds. So this search can find leads, and only
now and then something close to proof. Copies within a day of the target do best.

**Our chances.** For all 62 mergers together we expect 0.024 real copies of that loudness in the recordings, about 1 in 40
that there is one at all. Silence is the likely answer, and it would say little about how often mergers are lensed.

**Is the scale of the odds right?** Added up over all pairs, the odds should give the number of real copies we expect. In the
mock searches they add up to 0.06 on average. From the lens model we expect 0.08 (signal-to-noise ratio 5.5 to 14).
