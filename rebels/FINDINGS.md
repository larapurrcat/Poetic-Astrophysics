# Rebels: first results (21 Dec 2026)

![census](figures/rebels_census.png)

**Sample.** 297 black hole mergers, the exact event list and PE runs LVK used for the GWTC-6.0
population paper (GWTC-1 to GWTC-6.0, FAR < 1/yr). Posterior samples from the public Zenodo releases.

## 1. Who are the rebels?
"Confident wrong-way spinner" = posterior odds of chi_eff < 0 above 10:1 **and** more than 50% probability
that chi_eff < -0.1 (so not just "spin is zero and noise tipped it negative", like the very loud GW250114).

| Event | m1, m2 (suns) | chi_eff (90%) | odds chi_eff<0 | Same verdict in every waveform model? |
|---|---|---|---|---|
| GW241110 | 16 + 8 | -0.34 (-0.51, -0.12) | 212:1 | yes (85 to 200:1) |
| GW250813 | 34 + 29 | -0.18 (-0.32, -0.05) | 110:1 | yes (64 to 199:1) |
| GW241225 | 59 + 36 | -0.23 (-0.44, -0.02) | 25:1 | mostly (8 to 25:1) |
| GW230723 | 17 + 11 | -0.19 (-0.35, 0.00) | 18:1 | yes (13 to 18:1) |
| GW241127 | 58 + 26 | -0.13 (-0.29, 0.01) | 14:1 | model-dependent (8 to 317:1) |
| GW250818 | 19 + 9 | -0.18 (-0.37, 0.02) | 13:1 | yes (12 to 17:1) |
| GW240920 | 23 + 13 | -0.14 (-0.29, 0.03) | 11:1 | model-dependent (4 to 13:1) |

Only GW241110 and GW250813 are rock solid on their own. GW241110 was already studied by LVK
(GW241011/GW241110 paper, 2025). GW250813 is the one GWTC-6.0 flagged and did not study.

## 2. How sure can we be? (noise-only test)
We built a "mirror universe" where no binary spins wrong-way (LVK's own GWTC-6 spin population with
every chi_eff < 0 removed), gave every real event its own measurement noise, and counted how many
fake rebels appear. 2000 simulated catalogues.

- Whole catalogue: 7 confident rebels observed vs 6.9 expected from noise (p = 0.53). **Across the
  whole catalogue, the count of rebels is what noise alone would give.**
- **12-20 solar-mass window: 3 observed (GW241110, GW230723, GW250818) vs 0.38 expected (p = 0.009;
  about 0.03 after allowing for having looked in 4 mass windows).** No other window shows an excess.
- Our own population fit (Gaussian peak + broad component, with vs without any chi_eff < 0, nested
  sampling): whole catalogue ln BF = -3.4 (no need for wrong-way spins overall). In the 12-20 window
  ln BF = +0.2 (undecided) but it is the only window where the "clearly wrong-way" fraction
  (chi_eff < -0.1) comes out above zero: 9% (90%: 1 to 19%).

## 3. What it suggests about birth
- Binaries born together from one pair of stars should spin roughly with their orbit. Black holes
  that meet later in crowded star clusters get random spin directions, so about half of them land
  wrong-way.
- LVK's GWTC-6 population fit finds the "random-looking" broad spin component dominates at
  m1 of about 12-20 and above 45 solar masses, and is almost absent at 20-45. Our rebels follow that map:
  the 12-20 window is where they cluster. This sharpens the case that a cluster-born (dynamical)
  group lives at those masses.
- **GW250813 is the odd one out:** a rock-solid rebel at 34 solar masses, in the window where almost every
  binary spins with its orbit. A rebel among the obedient. It is the best single target for a
  detailed follow-up, exactly the study GWTC-6.0 says it did not do.

## Caveats (not done yet)
- No detector selection effects in our population fit (positive spins are slightly easier to detect,
  which would make our negative fractions conservative).
- Per-event likelihoods are estimated from posterior samples on a grid; checked against the samples
  to within 0.04 in probability.
- The 12-20 window comes from LVK's analysis of the same data, so it is not fully independent.

## Files
- `results/census.csv` every event; `results/summary.json` noise tests (overall and per window)
- `results/hier_fit_*.json` population fits; `results/waveform_check.csv` model checks
