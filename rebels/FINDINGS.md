# Rebels: what we found (updated 26 December 2026)

Most merging black hole pairs spin roughly the way they circle each other, like a ballroom where everyone
turns together. We looked for the ones that turn against the room.

**In short.** Of 297 black hole mergers, seven lean clearly backwards. None looks like a detector glitch. Two
hold up best (**GW241110** and **GW250813**), four are leaning, one is shaky. Noise alone would fake about three
to six of them, so the count is not the finding. The individual mergers have to carry it.

## 1. The scorecard
Each number is the chance (%) that the merger's effective spin points against its orbit (`chi_eff < 0`).

| Merger (suns) | Own data | Other waveforms | Lowest notes muted | LVK crowd models | Our harshest crowd | Grade |
|---|---|---|---|---|---|---|
| **GW241110** (16 + 8) | 99.5 | 98.8-99.5 | 97.9 | 98.6 / 99.2 | 95 (78-98) | firm |
| **GW250813** (34 + 29) | 99.1 | 98.5-99.5 | 96.5-99.0 | 90.4 / 96.1 | **28 (2-67)** | firm |
| GW230723 (17 + 11) | 94.6 | 92.8-94.6 | 90.2-91.5 | 87.8 / 89.1 | 66 (27-85) | leaning |
| GW241225 (59 + 36) | 96.1 | 89.2-96.1 | 95.3-95.7 | 96.1 / 95.5 | 76 (33-92) | leaning |
| GW241127 (58 + 26) | 93.4 | 88.8-99.7 | 98.4 | 94.4 / 92.1 | 60 (19-85) | leaning |
| GW250818 (19 + 9) | 93.0 | 92.0-94.4 | 83.6-92.1 | 81.5 / 80.6 | 58 (21-81) | leaning |
| GW240920 (23 + 13) | 91.5 | 80.3-93.1 | 77.5 | 69.1 / 77.9 | 6 (0-23) | shaky |

- **Own data:** the public posterior LVK itself uses for population work, with LVK's default priors.
- **Other waveforms:** three to five independent models of what a merger should sound like.
- **Lowest notes muted:** 20-30 Hz removed in one or both LIGO detectors, where hums and rumbles live. Runs with
  fewer than 100 independent samples are left out (two for GW240920, one for GW241225).
- **LVK crowd models:** the same data read with the expectation that this merger resembles its neighbours, using
  LVK's two published population models (ChiEffMixture / GTwoU).
- **Our harshest crowd:** the same idea, but assuming that ordinary pairs can *never* spin backwards.
- **Grades:** firm = 90% or more everywhere except our harshest crowd, leaning = 80% or more, shaky = below that
  somewhere. We chose these limits after seeing the numbers.

How the seven were picked: odds of `chi_eff < 0` above 10 to 1 **and** better than even odds of `chi_eff < -0.1`.
Two more mergers pass the first rule but not the second: GW250114 sits barely below zero, and GW240615 is a near miss.

## 2. Is it the black holes, or is it a glitch?
Three tests on each of the 19 detector recordings we could use (`code/glitch_check.py`):
does anything nearby rival the chirp, does every frequency band carry its share, and is anything hiding underneath
once the chirp is subtracted?

- **None of the seven looks like a glitch.** The band test gives 0.6 to 1.6 where pure noise gives about 1.
- **Would we have noticed one?** Six fake glitches of three strengths, hidden in two of the recordings, were all found
  at the right moment and pitch.
- **Two footnotes.** GW230723 has a low rumble in Hanford 2.2 seconds before the merger, where its chirp is just
  starting. GW250818 has a small blip in Livingston right after the merger, the kind that 19 tries should turn up once.
- LVK's own settings use the standard data channel for all seven, which we read as no glitch having been erased. For
  GW241110 and GW241127 they ignored everything below 30 Hz in Livingston.

## 3. Would noise alone make seven?
We simulated 20,000 catalogues in which no black hole spins backwards and gave each merger its own measurement noise
(`code/mirror_universe.py`). They contain **5.6** fake rebels on average. Our simulated noise is a little rougher than the
real one; matching it better brings that down to 2.6. So noise makes about three to six, and we see seven.

One mass range does stand out: between 12 and 20 suns we see three rebels where noise makes 0.3 (p = 0.004; p = 0.008
after trying every possible mass range). It leans on GW241110. Without it, the edge is weak (p = 0.08).

## 4. Where rebels live (already published by others)
How spins change with mass is **not our discovery**. LVK's population papers for GWTC-5.0 (arXiv:2605.27226) and
GWTC-6.0 (arXiv:2612.23189) find two mass ranges where spins get messier: roughly 12-20 suns, and above about 40.
Flanagan and others (arXiv:2606.14472) also find two, at about 18-30 suns and above about 45. A second paper by much of
the same team (arXiv:2607.00565) looks only at the lighter change and places it near 15 suns (11.4-19.5). It credits the
first signs of that one to Tong and others (2025) and Plunkett and others (2026), and the heavier one to Antonini and
others (2025). Our own fit, which also corrects for what detectors miss, agrees in part:

| Heavier black hole | Share clearly backwards (`chi_eff < -0.1`), LVK's GTwoU model | Our strict model |
|---|---|---|
| below 12 suns | 2% (0.5-6) | about 1% |
| 12-20 | 20% (7-38) | 9% (2-19) |
| 20-45 | **12% (5-21)** | **1% (0.1-5)** |
| above 45 | 22% (9-37) | 13% (3-25) |

The two models disagree most between 20 and 45 suns. Ours puts a hard wall at zero for ordinary pairs, so it forbids
what LVK's allows. That is why GW250813 looks like a lone rebel in our model and like one of several in theirs.

In our fit, a population with wrong-way spins beats one without by **16 to 41 to 1**, depending on the assumed mass
distribution. Nearly all of that comes from above 45 suns: allowing random spins only there already gives 13 to 1, while
allowing them only at 12-20 suns does worse than allowing none. Before we corrected for what detectors miss, the same
comparison pointed the other way. Treat it as a lean, not a proof.

## 5. What it could mean
Pairs born together from two stars should spin roughly with their orbit. Black holes that meet later, in a crowded star
cluster, can point any way. So a backwards spin hints at strangers who met, but it cannot prove it for any single pair.

## 6. What changed since the first version
- "Two rebel districts" is no longer our headline. The pattern was already published.
- GW250813 as a "lone rebel among the obedient" depends on our strict model. LVK's models give it 90-96%.
- "Noise gives about seven" is now "three to six". The first simulation used noise that was too rough.
- "Wrong-way pairs are 30 to 60% harder to hear" was too strong. It is 15-37% for `chi_eff` of -0.17 against +0.17, and
  24-53% for -0.32 against +0.32.
- Four of the seven, not two, stay above 10 to 1 in every waveform model. Two is the right number after all tests.
- The noise test, scorecard, glitch check and muted-notes test are new.

## 7. Limits
- We use 297 of the 298 mergers on LVK's list. We leave out GW190814, whose lighter object (2.6 suns) may not be a black hole.
- The mass ranges follow published analyses of the same data, so they are not an independent choice. LVK's own fit puts
  the edges near 11, 22 and 40 suns. Ours are 12, 20 and 45.
- Per-event likelihoods come from posterior samples on a grid, accurate to about 0.04 in probability.
- The correction for what detectors miss assumes a fixed mass and distance distribution. We varied its slope.
- No professional astronomer has reviewed this.

![Every merger's effective spin against mass](figures/rebels_census.png)

## Files
- `results/scorecard.csv` the table above, `results/checks/` the raw output of every test
- `results/census.csv` all 302 events, `results/waveform_check.csv` every waveform model
- `results/selection/` the population fits with the correction for what detectors miss, `results/hier_fit_*.json` without it
