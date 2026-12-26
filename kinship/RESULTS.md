# Kinship results, first full pass (2026-12-21)

350 mergers (every event with per-event parameter estimates on Zenodo, O1 to O4c), 61,075 pairs,
same waveform family and settings for all. Method and the checks it passed first: [GATE0.md](GATE0.md).

## Twins: no lensed pair, and the first lead did not survive vetting

*Updated 2026-12-26 after the vetting in [VETTING.md](VETTING.md).*

**Across the catalog there are no more look-alike pairs than chance would make.** 170 pairs pass the
first sieve (false-alarm probability below 1% against LVK-checked O4a pairs); about 150 are expected by
chance. Within each observing run the counts match chance closely (O4a 38 vs 39, O4b 56 vs 49,
O4c 20 vs 23). Pairs across runs show 39 vs ~20 expected. That excess is explained: mock catalogs without any
lensing also give about 35 such pairs (95% range 24 to 46).

**First lead, now retired: GW250906_122359 and GW250917_132154** (both O4c, 11 days apart), `data/twins_ranked.csv`
row 1. The recordings point to two different mergers: they do not line up with any shift a galaxy lens can make, and
they ask for different masses and spins. Luck alone makes a pair this good in a third of twin-free catalogs. What
follows is what the first pass saw.

| | GW250906_122359 | GW250917_132154 |
|---|---|---|
| detector-frame chirp mass | 9.42 (9.30 to 9.51) | 9.41 (9.35 to 9.47) |
| detector-frame masses | 12.6 + 9.3 | 13.0 + 9.1 |
| chi_eff | 0.04 | 0.09 |
| distance if *not* lensed | 1,190 Mpc | 690 Mpc |
| network SNR | 11.5 | 13.6 |

- Highest kinship score in the whole catalog (log10 B_LU = 5.96), above every one of the 3,828 O4a
  pairs LVK checked (their highest: 4.7).
- They are the only two O4c events with detector chirp mass between 9.2 and 9.7.
- The agreement is mostly in the masses (mass part about 10^4.6). The sky maps agree a little better than
  random (about 10^0.5). Spins are uninformative.
- The distance difference would mean the second image is magnified about 3 times more than the first
  (90% range 0.9 to 10; the second is the stronger one in 93% of the samples). This counts against the pair.
  In the simplest galaxy lens, a singular isothermal sphere, the image that arrives first is always the
  stronger one. In simulated realistic lenses the second image is louder in 40% of the pairs we could detect, and at
  least 3 times louder in 7%, so this alone does not decide it. *(Corrected 2026-12-25 and 2026-12-26.)*
- **How often luck does this:** 32% of mock catalogs without lensing contain a pair at least this good, and the
  average is 0.38 per catalog. *(Corrected 2026-12-26: this line used to say about 0.2, from an extrapolated tail.)*
  LVK has not yet published a lensing search on O4b/O4c that we could find.
- **What settled it:** the four checks in [VETTING.md](VETTING.md).

Other leads in new data (O4b/O4c, not covered by LVK's O4a paper): GW240830_211120 + GW240922_142106,
GW240629_145256 + GW250119_190238, GW241114_235258 + GW241130_110422. Each is at the level chance
produces a few times per catalog. With realistic odds (how common each kind of merger is, how rare lenses are) no
pair in the catalog comes close to 1 to 1. The best is GW231001_140220 + GW231004_232346 at about 1 to 600.

Cross-check: our top O3a pair, GW190728 + GW190930, is the pair LVK's O3 follow-up paper
([arXiv:2306.03827](https://arxiv.org/abs/2306.03827)) noted at about 1 sigma. LVK's main O3b candidate,
GW191103 + GW191105, ranks 57th for us (tier 1).

## Loners: the strangest mergers in the observed catalog

Loneliness = how few other mergers share an event's source-frame mass, mass ratio and spin (`scripts/loners.py`).
Black hole pairs and neutron star mergers are ranked separately (neutron star events look lonely partly
because there are few of them). Full lists: `data/loners_black_holes.csv`, `data/loners_neutron_star.csv`.

**Black hole loners, top 10**

| # | event | masses (source frame) | chi_eff | why it's lonely |
|---|---|---|---|---|
| 1 | GW231123_135430 | 149 + 92 | 0.03 | heaviest merger ever seen |
| 2 | GW241113_163507 | 19 + 14 | 0.50 | fast spin aligned with the orbit |
| 3 | GW241011_233834 | 20 + 6 | 0.50 | fast spin, uneven masses |
| 4 | GW190426_190642 | 106 + 76 | 0.24 | very heavy (marginal event) |
| 5 | GW241110_124123 | 16 + 8 | -0.31 | spins against its orbit |
| 6 | GW231028_153006 | 91 + 63 | 0.49 | heavy and fast-spinning |
| 7 | GW190521_030229 | 98 + 57 | -0.14 | the first "impossible" heavy merger |
| 8 | GW190403_051519 | 88 + 18 | 0.68 | very fast spin (marginal event) |
| 9 | GW231118_005626 | 21 + 11 | 0.39 | fast spin |
| 10 | GW200208_222617 | 79 + 11 | 0.63 | very uneven and fast-spinning (marginal event) |

**Neutron star loners:** GW190425 (heaviest double neutron star), GW230529 (in the mass gap),
GW191219 (31 + 1.2, most uneven pair), GW250206, GW200115. (GW190814's 2.6 solar-mass companion counts
as "neutron star" here by our cut at 3; it may be the lightest black hole.)

**The least lonely black hole merger in the catalog is GW250207_115645** (35 + 31, no spin):
the most ordinary merger we have.

Caveat: "lonely" is relative to the *observed* catalog. Heavy mergers are seen from farther away, so they
are over-represented compared with the real population.
