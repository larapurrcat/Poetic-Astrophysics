# Vetting the lead: GW250906_122359 and GW250917_132154

The pair scored highest of all 61,075 pairs in the first pass ([RESULTS.md](RESULTS.md)). These four checks
try to break it.

**Verdict (2026-12-26): retired. The recordings point to two different mergers, not one merger heard twice.**
The rule was to retire the pair if the odds were worse than 1 to 100. They are about 1 to 180,000 from the
published measurements alone, and far worse once the recordings themselves are compared.

![The crowd, tempo and twist tests](figures/vetting.png)

## Rules, written before running the checks (2026-12-26)

*Committed before the checks ran ([e6f7c0d](https://github.com/larapurrcat/poetic-astrophysics/commit/e6f7c0d)) and not changed since.*

**What we already knew when writing them.** The sky positions agree about 3.5 times better than random (our
own estimate). The second signal looks about 3 times more magnified than the first. The LVK catalog paper
says its analysis codes give different mass ranges for GW250906. GW250917 was analysed with only two
detectors, Hanford and Virgo.

| check | question | what we compute | fails if | supports the pair if |
|---|---|---|---|---|
| 1. Sky | Can both signals come from one point in the sky? | B_sky = 4 pi x integral of (map 1 x map 2), from LVK's official sky maps | B_sky < 0.1 | B_sky > 10 |
| 2. Crowd | How often does luck alone make a pair this good? | Mock catalogs without any lensing: every real event keeps its own measurement errors, masses are redrawn from the observed mass distribution, sky positions are rotated at random, arrival times are redrawn within each run. Same frozen score. p_luck = share of mock catalogs whose best pair scores at least 5.96 | p_luck > 10% | p_luck < 1% |
| 3. Waveform | Do the two recordings fit one source better than two? | Joint Bayesian analysis of the public detector data: one shared source (masses, spins, sky, orientation, phase) with separate loudness and arrival time, against two unrelated sources. Coherence ratio C, for each lens phase shift (0, 1/4, 1/2, 3/4 of a wave cycle) | log10 C < 0 for every phase shift (LVK's own tier-2 cut) | the sky, orientation and phase part of C beats 99% of the same data with sky and phase scrambled |
| 4. Gap | Does 11 days, with the louder copy second, look like a galaxy lens? | M = probability of this gap and loudness ratio for simulated galaxy lenses, divided by the same for unrelated pairs | M < 0.1 | M > 10 |

The gap check also asks why pairs from different observing runs pass the first sieve about twice as often as
expected (39 against about 20). It counts as explained if the mock catalogs reproduce 39 within their 95% range.

**Final verdict.** One number: the odds that the pair is lensed, combining C under realistic priors (how
common such masses are, how far away they merge, how rarely a galaxy lens sits in the way) with the gap
and loudness.

- better than 1 to 1: strong candidate, ask specialists to look
- between 1 to 1 and 1 to 100: still a lead, continue to deep vetting
- worse than 1 to 100: retired as a lead

If a single check and the final odds disagree, the odds decide, and the disagreement is reported.

## Results

| check | result | by the rules |
|---|---|---|
| 1. Sky | B_sky = 3.1 to 3.8 in all 20 combinations of LVK's official maps. 8 to 9% of random rotations match at least as well | neutral |
| 2. Crowd | 191 of 600 catalogs without lensing (32%) contain a pair at least this good | **fails** |
| 3. Waveform | log10 C = −3.6, −3.9, 2.9 and 2.8 for shifts 0, 1/4, 1/2 and 3/4. With sky and phase scrambled, 8 to 10% of cases do at least as well | does not fail, does not support |
| 4. Gap | M = 1.5 (1.2 to 1.5 for other draws of the population model) | neutral |
| **Final odds** | **1 to 10<sup>15</sup>** with the recordings, 1 to 180,000 without them | **retired** |

The extra pairs across observing runs are explained. Catalogs without lensing give 35 of them on average
(95% range 24 to 46), and the real catalog has 38 when scored the same way.

### What the recordings show

By the letter of our rule check 3 does not fail, because two of the four shifts fit. Looking closer turned up
two problems. We did not write these two tests down beforehand. The pair is retired without them, but they are what
shows that these are two mergers.

**The twist is wrong.** A lens can shift the phase of a copy, but only by fixed amounts. In 881,000 simulated
image pairs behind single galaxies, the later image is shifted by 0 or by 1/4 of a cycle, never by 1/2 or 3/4.
The recordings ask for a shift between 169° and 287° (99% range), which excludes 0° and 90°. The planted twin
in the figure was turned by 90° on purpose, and its curve peaks there (99% range 62° to 180°).

**The tempo differs.** The chirp mass sets how fast a signal sweeps upwards. On its own it is the same for both
events, 9.41, which is why they looked like twins. But most of its uncertainty comes from not knowing the mass
ratio and spins. For any one choice of those, GW250906 asks for a chirp mass 0.7 to 0.8% higher than GW250917, in
the recordings and in LVK's own posterior samples, for all four of their analyses (3.3 to 4.2 times the
measurement error). Those include precessing spins. Copies of one wave must agree here, because a lens does not
change the tempo.

How often would noise alone do this to a real twin? We fitted both recordings twice, once with separate and once
with shared masses and spins. Sharing makes the fit worse by 8.2 in log likelihood. For 120 planted twins the
same number is 1.6 on average, and none loses more than 4.4. For ideal noise, a real twin would lose this much
roughly once in 400 to 1,100 cases.

### Would a real twin have passed?

Not at this mass and loudness, and that is worth knowing. We planted three twins with the masses and loudness of this
pair into simulated noise and ran them through the same analysis. They end at odds of 1 to 700, 1 to 8,600 and
1 to 1,800, so our rule would have retired them too. The recordings are not the problem. Mergers near 10 solar masses
are the most common kind and lenses are rare, so chance is hard to rule out even when everything matches.

So being retired does not by itself prove that a pair is no twin. The recordings are what separates the two cases.
For the best shift a galaxy can make, log10 C is 7.9, 6.7 and 7.6 for the planted twins and −3.6 for this pair. We had
turned all three by 90°. Their measured shifts peak at 90°, 79° and 73°, and in the third case 0° fits as well as 90°.

### Which twins could be proven?

We asked the same question for every black hole merger in the catalog. If a perfect twin of it had arrived one day
later and equally loud, what odds would the published kind of measurements give? They would be better than 1 to 100 for
65 of 341 mergers and better than even for 12. For a gap of ten days the numbers are 26 and 5.

These are strange mergers, which have few look-alikes, and very loud ones, which are measured best. Of the ten
loneliest black hole mergers in [RESULTS.md](RESULTS.md), seven would pass 1 to 100. Of the other 331, 58 would. A
new search has the best chances there. This is a first estimate. It trusts the population model for rare mergers, where the
model is least certain. All values: `data/vetting/provable_twins.csv`.

### Why the first pass was fooled

The kinship score blurs every measurement slightly before comparing them. In chirp mass that blur is 0.03 to
0.04 solar masses. The two signals differ by 0.065 at equal mass ratio and spins, and the recordings measure that
to 0.016. So the score was too blurred to see the difference. We had tuned the blur in Gate 0 to reproduce
LVK's published O4a scores, so quick overlap scores in general may have this blind spot for light mergers,
where the tempo is measured best. For 51 of our 170 first-sieve pairs the tempo differs by more than 3 times the
error (exploratory, from the published samples, not calibrated on planted twins).

## Realistic odds for the whole catalog

The first pass treated all masses as equally likely. The odds below count how common each kind of merger is
(LVK's GWTC-6.0 population model) and how rarely a galaxy sits in the way at each distance. They use masses,
spins, sky, distances and the time gap, but not the waveform phase.

| rank | pair | gap (days) | odds of being lensed |
|---|---|---|---|
| 1 | GW231001_140220 + GW231004_232346 | 3.4 | 1 to 590 |
| 2 | GW230707_124047 + GW230708_230935 | 1.4 | 1 to 850 |
| 3 | GW250629_055036 + GW250629_121304 | 0.3 | 1 to 1,300 |
| 4 | GW230922_040658 + GW231005_021030 | 12.9 | 1 to 1,600 |
| 5 | GW250830_032709 + GW250912_064008 | 13.1 | 1 to 1,900 |
| 115 | GW250906_122359 + GW250917_132154 | 11.0 | 1 to 180,000 |

- **No pair in the public catalog is a convincing twin.** Added up over all pairs, we expect 0.01 lensed pairs
  that our quick score can see.
- The old lead falls to 115th because mergers near 10 solar masses are the most common kind, and light
  mergers are only heard nearby, where few galaxies sit in the way.
- Full list: `data/vetting/odds_catalog.csv` (9,086 pairs). The other pairs scored too low to matter. Seven
  events with a neutron star are outside the black hole population model and are not ranked.

## How we checked the checks

- **Our likelihood matches LVK's.** On 40 of their published samples per event, our signal-to-noise ratios agree
  within 0.1% on average and our log likelihoods within 0.04 (typical difference).
- **Two methods, one answer.** Nested sampling and importance sampling give the same log evidences within
  0.7 (natural log).
- **The lens simulator** reproduces the textbook round lens exactly and the standard lensing rate within 12%.
- **The mock catalogs** use the same code as the real one, which reproduces the first-pass score of the lead (5.964).
- **The crowd check does not hinge on one setting.** With less or more blur in the mock masses (0.03 or 0.10 instead of
  0.05), 27% and 22% of 200 catalogs contain a pair this good. The limit was 10%.

## Limits

- The joint analysis of the recordings uses a waveform without precession or higher harmonics. LVK's own
  samples include both and show the same tempo difference.
- The twist argument is for single galaxies. A galaxy cluster can in rare cases shift a later image by 3/4 of
  a cycle, but then an earlier image was missed. The tempo argument does not depend on the lens.
- The very small final odds assume ideal noise and should be read as "ruled out", not as a precise number.
- No professional astronomer has reviewed this yet.

## Repeat it

Data: LVK posterior samples and sky maps (Zenodo 24406113), population model (Zenodo 25102420), and 4 kHz strain
from GWOSC. Python packages: `lalsuite numba nautilus-sampler healpy astropy h5py pandas scipy matplotlib`.
Scripts in `scripts/vetting/`, each with its usage at the top:

| script | what it does |
|---|---|
| `sky.py` | check 1, from the official sky maps |
| `crowd.py` | check 2, catalogs without lensing |
| `joint.py` | check 3, one source or two, and planted twins (`--planted 1`) |
| `scramble.py` | check 3, the same data with sky and phase scrambled |
| `tempo.py` | the tempo test, from LVK's samples and from the recordings |
| `lenses.py`, `population.py` | simulated galaxy lenses, and how common mergers are |
| `gap.py` | check 4 |
| `odds.py` | the final odds for the lead or a planted twin, realistic odds for the catalog, and which twins could be proven |
| `check_likelihood.py` | our likelihood against LVK's |
| `figure.py` | the figure above |

Results are in `data/vetting/`.
