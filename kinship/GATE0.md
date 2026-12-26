# Gate 0: can our twin detector see what LVK sees?

Before looking at any new data (O4b, O4c and cross-run pairs), the kinship score had to pass three checks.
All thresholds below were written down **before** the full-catalog run.

## 1. Reproduce LVK's published O4a pair scores

LVK's GWTC-4.0 lensing paper ([arXiv:2512.16347](https://arxiv.org/abs/2512.16347)) published the posterior
overlap score for every pair of O4a binary black holes ([Zenodo 18163632](https://zenodo.org/records/18163632),
`Figure2/PO_final_results.csv`). We recomputed it from the public GWTC-4.0 posterior samples
(IMRPhenomXPHM-SpinTaylor, the same waveform LVK used) with our own code (`scripts/overlap.py`).

| check | result |
|---|---|
| pairs compared | 3,486 |
| rank correlation, all pairs | 0.90 |
| rank correlation, pairs above the floor (1,179) | **0.95** (linear 0.87) |
| LVK's top-10 pairs found in our top-10 | **9 of 10** |
| LVK's top-50 in our top-50 | 39 of 50 |
| LVK's #1 pair (GW231113_200417 + GW231223_202619) | LVK 4.88, ours 4.95 |

Tier-1 flags match too: LVK's posterior-overlap test flagged 38 O4a pairs at false-alarm probability
below 1%; ours flags 38, and **32 are the same pairs** (37 of LVK's 38 are in our top 100). LVK then
re-analysed all of them jointly and found none was lensed, so these 38 also show what tier-1 false alarms
look like.

One setting was tuned here and then frozen: the KDE smoothing width (0.08 x Scott's rule). Scott's rule
over-smooths these sharply peaked posteriors; 0.08 gives a one-to-one slope against LVK.
Output: `data/pairs_o4a.csv`, `data/gate0_o4a_matched.csv`.

## 2. Recover fake lensed twins

We can't run full parameter estimation on simulated signals here, so we built fake twins at the posterior
level (`scripts/injections.py`): for each of the 88 O4a events, one "true" binary, seen twice with
independent noise, the second image equal, 1.5x or 2x fainter. 792 fake twins in total, scored against
the 3,828 real O4a pairs (which LVK found contain no lensed pair) as background.

| second image | median score | found at false-alarm prob. < 1% | < 0.1% | < 10% |
|---|---|---|---|---|
| equally bright | 2.43 | **51%** | 16% | 78% |
| 1.5x fainter | 1.80 | 36% | 9% | 69% |
| 2x fainter | 1.36 | 24% | 6% | 62% |

What this tells us, honestly: the overlap score alone is a **sieve, not a verdict**. About half of the
equal-brightness twins rise above the top 1% of unrelated pairs. That's the same picture LVK reports:
posterior overlap is their tier-1 filter, and only joint re-analysis of both signals (their tiers 2 and 3)
can claim a lensed pair.

**Twins of precisely measured events are easier to recognise.** Count an event's look-alikes as the other
O4a mergers whose posteriors overlap with it (log10 overlap above 0). Fake twins of events with 0 to 2
look-alikes were found 72% of the time, and those of events with 25 or more only 31% (rank correlation
-0.35, p = 0.0007). Mass precision is the likely reason: the narrower an event's chirp-mass range, the
fewer look-alikes it has (rank correlation 0.75) and the more often its twin is found (-0.48).

*Corrected 2026-12-25:* an earlier version said that a twin would stand out most among the "loners". That
does not hold for the loner ranking in [RESULTS.md](RESULTS.md), which is about unusual masses and spins.
How crowded an event is in that ranking does not predict whether its twin is found (0.13, p = 0.22).

## 3. Pre-registered rules for the full run (frozen 2026-12-21, before scoring O4b/O4c/cross-run pairs)

- **Score:** log10 B_LU = log10 overlap + log10 R(time gap). R is fitted to LVK's own O4a time-delay
  factors (`scripts/time_delay.py`, rms 0.06); for gaps longer than 220 days it is extrapolated
  (an assumption, stated wherever it matters).
- **Background:** the 3,828 real O4a pairs, each with its own score and time gap.
- **Tier-1 "worth a closer look":** false-alarm probability below 1% against that background
  (log10 B_LU above the background's 99th percentile, which is **2.31**).
- **Catalog-level honesty:** with ~60,000 pairs, ~1% of them (~600) are expected above tier 1 by chance.
  Each candidate is reported with the expected number of chance pairs at least as high. Nothing is
  called a lensed twin unless a later joint analysis (deep vetting, grant stage) supports it.
- **Same data treatment for every event:** IMRPhenomXPHM(-SpinTaylor) posteriors where available
  (all O1 to O4c events), 3,000 samples per event, the same 8 parameters, the same fixed smoothing.
- **Cheap pre-screens** (skip the exact calculation, keep the floor value): detector chirp masses clearly
  disagree, or the Gaussian-approximate overlap is below 10^-10. Checked on O4a: no pair with an exact
  score above 10^-6 is lost.
