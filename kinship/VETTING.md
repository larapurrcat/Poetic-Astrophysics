# Vetting the lead: GW250906_122359 and GW250917_132154

The pair scored highest of all 61,075 pairs in the first pass ([RESULTS.md](RESULTS.md)). These four checks
try to break it.

## Rules, written before running the checks (2026-12-26)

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
