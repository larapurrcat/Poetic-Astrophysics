# Kinship: lensed twins and lonely mergers

Every black hole merger that LIGO, Virgo and KAGRA have measured leaves a "fingerprint": the masses,
spins and sky position the data allow. This project compares every merger's fingerprint with every
other merger's.

- **Twins.** If a galaxy sits between us and a merger, its gravity can bend the same gravitational wave
  along two paths, so one merger arrives twice, days to months apart. Twins share masses, spins and sky
  position. No lensed twin has been confirmed yet.
- **Loners.** The same comparison tells us which mergers have no look-alikes at all: the most unusual
  black hole pairs in the catalog.

## Status

- [x] Data: posterior samples for all 350 events with per-event parameter estimates on Zenodo, O1 to O4c
  (GWTC-2.1, GWTC-3, GWTC-4.0/4.1, GWTC-5.0, GWTC-6.0; GW170817's samples are only on the LIGO DCC).
  IMRPhenomXPHM / XPHM-SpinTaylor for every event where it exists, so all pairs are compared like for like.
- [x] **Gate 0 passed**: reproduces LVK's published O4a overlap scores (rank correlation 0.95) and
  recovers fake lensed twins; thresholds frozen before the full run. See [GATE0.md](GATE0.md).
- [x] Full twin ranking over 61,075 pairs: no lensed twin found. See [RESULTS.md](RESULTS.md)
- [x] Loner ranking (black holes and neutron star mergers separately)
- [x] **Top lead vetted and retired.** The recordings of GW250906 + GW250917 point to two different mergers. Rules set
  before the checks, four checks, a joint re-analysis of both recordings. See [VETTING.md](VETTING.md)
- [x] Realistic odds for the catalog: no pair comes close to even odds (`data/vetting/odds_catalog.csv`)
- [x] **Faint second copies searched, none found.** We listened for second copies of the 62 mergers whose twin could be
  proven, 7 of the 10 loneliest among them, in LVK's lists of half-heard signals (60,827 comparisons). The best pair
  reaches odds of 1 to 430, a lead needed 1 to 35. Rules set before looking. See [FAINT.md](FAINT.md)
- [ ] Possible next steps: a sharper kinship score that compares tempo at equal mass ratio and spins, tested on planted
  twins before use. Or a check of every new signal, once the detectors listen again (expected from mid January 2027,
  [observing plan](https://rtd.igwn.org/projects/userguide/en/latest/capabilities.html))

## Layout

- `scripts/list_catalog_files.py`: list every per-event PE file on Zenodo -> `data/catalog_files.csv`
- `scripts/fetch_table.py`, `scripts/fetch_whole.py`: pull only the posterior table we need
- `scripts/overlap.py`: the kinship (posterior overlap) statistic
- `scripts/pair_scores.py`: score all pairs; `scripts/rank_twins.py`: add time-delay factor and false-alarm probabilities
- `scripts/time_delay.py`: time-delay factor fitted to LVK's O4a values -> `data/time_delay_fit.json`
- `scripts/gate0_compare.py`, `scripts/injections.py`: Gate 0 checks
- `scripts/vetting/`: everything used to test a lead (listed in [VETTING.md](VETTING.md)); results in `data/vetting/`
- `scripts/faint/`: the search for faint second copies (listed in [FAINT.md](FAINT.md)); results in `data/faint/`

Posterior samples themselves (~1.5 GB) are not in git; they are re-creatable with the fetch scripts.

## Data credits

LIGO Scientific Collaboration, Virgo Collaboration and KAGRA Collaboration public data releases on
Zenodo: GWTC-2.1 (6513631), GWTC-3 (8177023), GWTC-4.0 (17602505), GWTC-4.1 (20275769),
GWTC-5.0 (20348005, 20348006), GWTC-6.0 (24406113), GWTC-4.0 lensing (18163632),
GWTC-6.0 population (25102420). Detector recordings: GWOSC, 4 kHz.
