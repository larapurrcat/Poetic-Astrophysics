---
id: rebels-wrong-way-black-holes
name: "Rebels: seven black hole pairs that seem to spin backwards"
batch_count: null
short_description: "We tried to break every one of them. Two hold up best, four are leaning, one is shaky."
claim: "Of 297 binary black hole mergers in the public LIGO-Virgo-KAGRA catalogue, seven lean clearly backwards: their data favour a negative effective spin (chi_eff < 0) by more than 10 to 1, and chi_eff < -0.1 by better than even odds. None looks like a detector glitch, and two, GW241110 and GW250813, stay at 90% or more in every test of their own data and under both published LVK population models we tried."
claim_type: confirmation
kind: "binary black hole mergers (gravitational waves)"
uat:
  - Gravitational wave astronomy
  - Astrophysical black holes
moving: false

discoverer: "Lara (@purrcateth)"
discovered_date: "2026-12-21"

viewer: figure

images:
  cutout: "findings/assets/rebels-wrong-way-black-holes/cutout.webp"
  cutout_label: "Seven real recordings, same order as the chart. Both LIGO detectors added together, last 0.4 s before each merger, 24-400 Hz"
  crosshair: false
  fov_arcsec: null
  figure: "findings/assets/rebels-wrong-way-black-holes/figure.webp"
  figure_caption: "Each hill shows where one merger's spins may point. Harshest test: assume ordinary pairs never spin backwards."

coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null

identifiers: ["GW241110_124123", "GW250813_021200", "GW230723_101834", "GW241225_082815", "GW241127_061008", "GW250818_020858", "GW240920_073424"]

summary_rows:
  - label: "mergers searched"
    value: "297"
    dim: "LVK's GWTC-6.0 population list"
  - label: "lean clearly backwards"
    value: "7"
  - label: "noise alone would fake"
    value: "3 to 6"
    dim: "simulated catalogues with no backwards spins"
  - label: "look like a glitch"
    value: "0 of 7"
    dim: "19 detector recordings checked"
  - label: "GW241110"
    value: "99.5% backwards"
    dim: "99% under LVK's crowd models, 95% under our harshest"
  - label: "GW250813"
    value: "99.1% backwards"
    dim: "90-96% under LVK's crowd models, 28% (2-67%) under our harshest"

viewer_data: {}

reproduce:
  command: "python3 findings/code/rebels-wrong-way-black-holes/scorecard.py findings/code/rebels-wrong-way-black-holes scorecard.csv"
  files:
    - path: findings/code/rebels-wrong-way-black-holes/README.md
      label: How to rerun everything from the public data
    - path: findings/code/rebels-wrong-way-black-holes/scorecard.csv
      label: Every test for all seven, side by side
    - path: findings/code/rebels-wrong-way-black-holes/scorecard.py
      label: Rebuilds the scorecard from the result files
    - path: findings/code/rebels-wrong-way-black-holes/census.py
      label: Wrong-way odds for all 297 mergers
    - path: findings/code/rebels-wrong-way-black-holes/glitch_check.py
      label: Three glitch tests on each detector recording
    - path: findings/code/rebels-wrong-way-black-holes/mute_test.py
      label: Mutes the 20-30 Hz notes and asks again
    - path: findings/code/rebels-wrong-way-black-holes/crowd_odds.py
      label: Judges each event against its neighbours
    - path: findings/code/rebels-wrong-way-black-holes/mirror_universe.py
      label: Counts the rebels that noise alone would fake
  repo: "https://github.com/larapurrcat/poetic-astrophysics/tree/main/rebels"
  data_inputs: "LVK posterior samples: Zenodo 6513631, 22685054, 20275769, 20348005, 20348006, 24406113. LVK GWTC-6.0 population release: Zenodo 25102420. LVK sensitivity injections: Zenodo 22286569. Strain: gwosc.org"

credit:
  observed_by: "LIGO, Virgo and KAGRA Collaborations"
  measured_by: "LVK parameter estimation (public posterior samples)"
  found_by: "Lara (@purrcateth), with analysis run by Claude (Anthropic)"

data:
  survey: "LIGO-Virgo-KAGRA O1-O4c"
  release: "GWTC-2.1, GWTC-3, GWTC-4.1, GWTC-5.0, GWTC-6.0"
  usage_rules: "CC BY 4.0 (GWOSC and the LVK releases on Zenodo)"

known_check:
  date: "2026-12-26"
  sources:
    - "GWTC-6.0 catalogue, arXiv:2612.23563 (flags GW250813 and GW250818)"
    - "LVK paper on GW241011 and GW241110 (GW241110 already reported as anti-aligned)"
    - "LVK population papers, arXiv:2605.27226 and arXiv:2612.23189, and Flanagan and others, arXiv:2606.14472 and arXiv:2607.00565 (how spins change with mass)"
  result: "LVK had already flagged GW241110, GW250813 and GW250818, and the link between spin and mass is published. We found no dedicated study of GW250813. New here: one set of tests applied to all seven."

reported_to: "not yet"
---

## Plain-language summary
Two black holes that circle each other also spin, and most pairs spin roughly the way they circle, like a ballroom where everyone turns together. Seven pairs seem to turn against the room, which is a clue to how they met: partners born side by side tend to spin alike, while strangers who meet in a crowded star cluster can spin any way at all.

## Introduction
The latest LIGO-Virgo-KAGRA catalogue points at two backwards mergers and says it does not study them in detail. So we asked the whole catalogue one question: which pairs really lean backwards, and how hard do you have to push before they stop?

## Methods
We kept every merger whose public posterior favours chi_eff < 0 by more than 10 to 1 and chi_eff < -0.1 by better than even odds. Then we tried to break the seven that passed. We searched the raw recordings for glitches (and hid fake ones to be sure we would catch them), swapped waveform models, muted the lowest notes, and judged each event against its neighbours with two LVK population models and a harsher one of our own.

## Results
| Merger (suns) | Own data | Other waveforms, muted notes | LVK crowd models | Our harshest crowd | Grade |
|---|---|---|---|---|---|
| GW241110 (16 + 8) | 99.5% | 98-99% | 99% | 95% | firm |
| GW250813 (34 + 29) | 99.1% | 96-99% | 90-96% | 28% | firm |
| GW230723 (17 + 11) | 95% | 90-95% | 88-89% | 66% | leaning |
| GW241225 (59 + 36) | 96% | 89-96% | 95-96% | 76% | leaning |
| GW241127 (58 + 26) | 93% | 89-99.7% | 92-94% | 60% | leaning |
| GW250818 (19 + 9) | 93% | 84-94% | 81% | 58% | leaning |
| GW240920 (23 + 13) | 91% | 77-93% | 69-78% | 6% | shaky |

Firm means 90% or more in every column but the harshest, leaning means 80% or more. None of the seven looks like a glitch. The count itself proves little, because noise alone would fake three to six of them, so each merger has to stand on its own. GW241110 does, everywhere. GW250813 does until we assume that ordinary pairs never spin backwards, and then it falls to 28%.

## Discussion
We set the grades after seeing the numbers, and none of this shows where any single pair was born. GW250813 is the one to watch. Its recording says backwards in every test, so whether you believe it depends on how rare you think backwards pairs are among its neighbours. A dedicated reanalysis, or more mergers between 20 and 45 suns, would settle it.
