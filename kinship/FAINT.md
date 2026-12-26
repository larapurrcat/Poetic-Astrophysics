# Listening for faint second copies

If a galaxy sits in the way, one merger can reach us twice. The second copy can be too faint for LVK's main catalog
and still sit in their public lists of half-heard signals: 7,081 signals from 2019 to 2025, all with fewer than two false
alarms per day. We search those lists for second copies of the mergers whose twin we could hope to prove
([VETTING.md](VETTING.md), "Which twins could be proven?"). Many of them are loners.

**Status: no second copy found (27 December 2026).** The best pair reaches odds of 1 to 430. A lead needed 1 to 35. The
rules were [saved here](https://github.com/larapurrcat/Poetic-Astrophysics/commit/23f7a458d98f3be67de528de3815477f170e24a7)
before the first signal near one of these mergers was compared with it. We found and repaired a mistake after the first
look. It did not change the verdict.

![How alike luck sounds, what luck gives and what we found, and how convincing a real copy would be](figures/faint.png)

## Results

**No second copy found.** We compared 60,827 pairs with 6,739 signals. 273 of the signals (4%) had to be left out by our
rules. The best pair reaches odds of 1 to 430. A lead needs 1 to 35, because 5% of the mock searches get that far by luck
alone. 73% of them contain a pair at least as good as our best one. Added up over all pairs our odds give 0.03 copies, the
same as luck does in the mock searches (0.02 to 0.06).

| pair | gap (days) | signal-to-noise | match | odds of being a second copy |
|---|---|---|---|---|
| GW190706_222641 + T190707_083226 | 0.4 | 8.0 | -8.6 | 1 to 430 |
| GW241127_061008 + GW241125_021559 | -2.2 | 7.4 | -6.5 | 1 to 560 |
| GW191109_010717 + T191122_214924 | 13.9 | 8.8 | -9.3 | 1 to 1,000 |
| GW250912_064008 + GW250910_232545 | -1.3 | 7.5 | -9.0 | 1 to 1,000 |
| GW190426_190642 + T190426_222319 | 0.1 | 5.6 | -12.5 | 1 to 1,200 |

The second name is the half-heard signal. Names with a T are ours, for signals from 2019 and 2020 that have no name in LVK's
lists. All 8,180 pairs with a match above -17 are in `data/faint/pairs.csv`.

**The loners stay alone.** Seven of the ten loneliest black hole mergers were among the 62 targets:

| loneliest | merger | signals compared | best odds |
|---|---|---|---|
| 1 | GW231123_135430 | 929 | 1 to 64,000 |
| 2 | GW241113_163507 | 1,171 | 1 to 25,000 |
| 3 | GW241011_233834 | 1,102 | 1 to 12 billion |
| 4 | GW190426_190642 | 785 | 1 to 1,200 |
| 5 | GW241110_124123 | 1,173 | 1 to 760,000 |
| 6 | GW231028_153006 | 1,063 | 1 to 1,600 |
| 8 | GW190403_051519 | 657 | 1 to 1,500 |

**The best pair may be two real mergers.** LVK's lists only half-heard the second signal. Another team found it in the
same recordings and published it as a merger with a 94% chance to be real,
[GW190707_083226](https://gwosc.org/eventapi/html/IAS-O3a/GW190707_083226/v1/)
([Olsen et al. 2022](https://arxiv.org/abs/2201.02252)). So two heavy mergers reached us ten hours apart. We looked closer,
outside our rules (`closeup.py`, `unrelated.py`):

- A wider search finds a template that fits the second signal better than any we had tried. This lowers the match to -11.4
  and the odds to about 1 to 2,500.
- If the signal is a real merger, a copy has to compete with unrelated mergers instead of noise. We planted 2,400 unrelated
  ones, and 4% of those as loud as this signal match GW190706_222641 at least as well. The odds are then about 1 to 300.

Either way two separate mergers are far more likely, and it is no lead. We know of no published test of this pair.

In the second pair only Hanford heard the signal. LVK expects 1.4 false alarms like it per day and gives it a 5% chance to
be real.

**LVK's own searches.** LVK looked for faint copies in O3 ([arXiv:2304.08393](https://arxiv.org/abs/2304.08393)) and in O4a,
until January 2024 ([arXiv:2512.16347](https://arxiv.org/abs/2512.16347)), and reports no convincing lensed pair. We know of no
published search for the signals from April 2024 to November 2025, which are 70% of our comparisons.

**What this does not say.** It does not say that mergers are never lensed. The chance that these recordings hold a real
faint copy at all was only about 1 in 40. We can only see copies that LVK's searches listed, and LVK's own searches for
faint copies in O4a dug deeper than these lists. The odds depend on simulated lenses and on LVK's population model. No
professional astronomer has checked this work yet.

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

The numbers in this section are from before the repair described below.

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

## A mistake, found after the first look

LVK's samples give the spin angles and the phase of a merger at one moment: when its signal passes a reference frequency.
We had assumed 20 Hz for every target. Only after the first search did we compare our likelihoods of the targets' own
samples, in their own recordings, with LVK's. For 13 of the 62 targets the two had little to do with each other. LVK had
used a reference frequency of 3 to 19 Hz for them. All 13 are heavy, and GW231123, the loneliest merger of all, is one of
them. There we had listened for a slightly different merger: GW231123 matched its own recording with -54 instead of -8. A
real copy could have slipped through.

We now read this number from LVK's files for every target (`settings.py`, `settings.csv`), and our likelihoods follow
LVK's (`own.py`, `own.csv`). The correlation is 0.84 in the middle, and 0.77 to 0.91 for 12 of the 13. The 13th is
GW190706_222641, where LVK left Virgo out. Without Virgo it reaches 0.84 as well. Four of the loudest targets stay between
0.2 and 0.5. They had the right frequency from the start and match their own recordings well. There, small differences in
noise curves and calibration probably outweigh the differences between the samples.

Then we repeated everything that involves the 13 targets: planted copies, chance matches, mock searches and the search
itself. The rules did not change, and neither did the verdict. The best pair of the first search had reached 1 to 540.

We also changed the mock searches after the first look. They now swap signals within the same observing run, because the
runs differ in how many very faint signals they list. In the first search 90% of these mock searches had beaten our best
pair, which looked suspicious. After the repair it is 73%.

| | when we wrote the rules | now |
|---|---|---|
| luck's best pair, typically | 1 to 187 | 1 to 262 |
| limit for a lead (5% of the mock searches beat it) | 1 to 23 | 1 to 35 |
| real faint copies: typical odds | 1 to 200 | 1 to 200 |
| real faint copies: share that would pass as a lead | 27% | 34% |
| real faint copies: share that would beat even odds | 6% | 5% |

**The scale of the odds, checked again.** The odds in the mock searches now add up to 0.03 on average, although we expect
0.08. So we compared two counts, for signals with a signal-to-noise ratio of 7.5 to 10: how many chance signals reach
certain odds, and how many planted copies do (`weigh.py scale`, `scale.csv`). If the odds were exact, the ratio of the two
would be the odds themselves. It is two to three times as high. So our odds are too careful by about that much, and the
best pair would be at 1 to 150 or 1 to 200 rather than 1 to 430. That is still no lead, and the comparison with the mock
searches does not depend on it.

## Repeat it

About 18 GB of recordings and three to four hours on four cores, most of it for downloads. The scripts are in `scripts/faint/`,
the results in `data/faint/`. Each script explains its arguments at the top.

| step | script | gives |
|---|---|---|
| 1 | `lists.py` | one table of LVK's half-heard signals, from Zenodo records 5759108, 5546665, 20276095, 20348004 and 24406545 |
| 2 | `recordings.py`, `live.py` | 96 seconds of public strain around every signal, and the times when one, two or three detectors were running |
| 3 | `settings.py`, `own.py` | the reference frequency of every target (`settings.csv`), and the check that every target is recognised in its own recording (`own.csv`) |
| 4 | `search.py best`, `search.py pairs --window far` | the best template for every signal, and how well signals from other times match the targets |
| 5 | `copies.py` | 1,984 planted copies, 32 per target (`copies.csv`) |
| 6 | `weigh.py alike`, `crowd`, `real`, `scale` | how alike luck sounds (`alike.csv`), the mock searches (`crowd.csv`), 992 copies as galaxy lenses make them (`planted.csv`), and the scale of the odds (`scale.csv`) |
| 7 | `search.py pairs --window near`, `weigh.py pairs` | the search itself (`pairs.csv`) |
| 8 | `closeup.py`, `unrelated.py` | a close look at one pair, and how well unrelated mergers match its target |
| 9 | `draw.py` | the figure |

`match.py` does the listening. `rates.py` says how many real copies to expect, with the simulated lenses and the population
model from `scripts/vetting/`.
