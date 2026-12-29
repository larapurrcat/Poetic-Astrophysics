---
id: rebels-wrong-way-black-holes
name: "One rebel, six suspects: black hole pairs that seem to spin backwards"
batch_count: null
short_description: "Seven black hole pairs seem to spin backwards. We measured the strongest again from the raw recording. It held."
claim: "GW241110 is the strongest candidate for a black hole pair that spins backwards: our independent measurement from the raw LIGO strain gives chi_eff = -0.32 (-0.51 to -0.07), and only 3 of 1,000 ordinary mergers hidden in the same recording look as backwards. One such case in a catalogue of 297 can still be luck, and six other suspects weaken once their neighbours weigh in."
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
  cutout_label: "Seven real recordings, the last 0.4 s before each merger. Bright is loud, and rising means the pair is closing in"
  cutouts:
    - src: "findings/assets/rebels-wrong-way-black-holes/cutout.webp"
      label: "Seven real recordings, the last 0.4 s before each merger. Bright is loud, and rising means the pair is closing in"
    - src: "findings/assets/rebels-wrong-way-black-holes/cutout-1.webp"
      label: "1 of 7: GW241110, 16 + 8 suns. The rebel. It held in every test"
    - src: "findings/assets/rebels-wrong-way-black-holes/cutout-2.webp"
      label: "2 of 7: GW241225, 59 + 36 suns. Open. With the same waveform LVK gets 91% backwards, we get 77%"
    - src: "findings/assets/rebels-wrong-way-black-holes/cutout-3.webp"
      label: "3 of 7: GW230723, 17 + 11 suns. Leaning. In its second story the pair wobbles and mostly spins forwards"
    - src: "findings/assets/rebels-wrong-way-black-holes/cutout-4.webp"
      label: "4 of 7: GW241127, 58 + 26 suns. Leaning. The loudest of the seven"
    - src: "findings/assets/rebels-wrong-way-black-holes/cutout-5.webp"
      label: "5 of 7: GW250818, 19 + 9 suns. Leaning, but only just"
    - src: "findings/assets/rebels-wrong-way-black-holes/cutout-6.webp"
      label: "6 of 7: GW250813, 34 + 29 suns. Open. 99% backwards alone, 29% in our harshest test"
    - src: "findings/assets/rebels-wrong-way-black-holes/cutout-7.webp"
      label: "7 of 7: GW240920, 23 + 13 suns. Open. The shakiest of the seven"
  crosshair: false
  fov_arcsec: null
  figure: "findings/assets/rebels-wrong-way-black-holes/figure.webp"
  figure_caption: "Only 3 of 1,000 ordinary mergers look as backwards. Among 297, luck would still produce one like it about half the time."

coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null

identifiers: ["GW241110_124123", "GW241225_082815", "GW230723_101834", "GW241127_061008", "GW250818_020858", "GW250813_021200", "GW240920_073424"]

summary_rows:
  - label: "GW241110, measured by us"
    value: "98.9% backwards"
    dim: "chi_eff -0.32 (-0.51 to -0.07) from raw strain; LVK with the same waveform: -0.31 and 98.8%"
  - label: "ordinary mergers that look as backwards"
    value: "3 in 1,000"
    dim: "none of them backwards, hidden in the same recording"
  - label: "the same by luck, in a catalogue of 297"
    value: "54%"
    dim: "4,000 made-up catalogues without a single backwards pair"
  - label: "hidden fakes our method read back"
    value: "18 of 20"
    dim: "true spin inside our 90% range; a perfect method gets 18 on average"
  - label: "GW250813, the one to watch"
    value: "99% backwards alone, 29% at worst"
    dim: "29% (3-65%) if ordinary pairs never spin backwards, 90-97% in LVK's crowd models"
  - label: "our own search, written from scratch"
    value: "hears all seven"
    dim: "without a hint, each as the loudest thing in its 68 minutes. Four days drawn by lot were silent, for LVK too"
  - label: "half-heard signals measured"
    value: "82, none makes the list"
    dim: "the one that nearly fooled us, GW240408, is heard by only one of the two LIGO detectors"
  - label: "the bet"
    value: "4 or 15 in the next 150"
    dim: "clearly backwards pairs between 20 and 45 suns, as two LVK models predict (ranges 1-8 and 7-25)"

viewer_data: {}

reproduce:
  command: "python3 findings/code/rebels-wrong-way-black-holes/check.py findings/code/rebels-wrong-way-black-holes"
  files:
    - path: findings/code/rebels-wrong-way-black-holes/README.md
      label: How to rerun everything from the public data
    - path: findings/code/rebels-wrong-way-black-holes/check.py
      label: Recomputes every number in a second, no downloads
    - path: findings/code/rebels-wrong-way-black-holes/what_you_should_see.txt
      label: What check.py prints
    - path: findings/code/rebels-wrong-way-black-holes/RULES.md
      label: The rules, written before the tests, with every change dated
    - path: findings/code/rebels-wrong-way-black-holes/measure.py
      label: Measures a merger's spins from the raw recordings
    - path: findings/code/rebels-wrong-way-black-holes/false_alarm_test.py
      label: Hides 1,000 ordinary mergers in the recording
    - path: findings/code/rebels-wrong-way-black-holes/scorecard.csv
      label: Every test for all seven, side by side
    - path: findings/code/rebels-wrong-way-black-holes/crowd_odds.py
      label: Lets each merger's neighbours weigh in
    - path: findings/code/rebels-wrong-way-black-holes/judge.py
      label: Judges the half-heard signals, the fakes and the noise
    - path: findings/code/rebels-wrong-way-black-holes/bet.json
      label: The bet, frozen before the next observing run
  repo: "https://github.com/larapurrcat/poetic-astrophysics/tree/main/rebels"
  data_inputs: "Strain: gwosc.org. LVK posterior samples: Zenodo 6513631, 22685054, 20275769, 20348005, 20348006, 24406113. LVK GWTC-6.0 population release: Zenodo 25102420. LVK sensitivity injections: Zenodo 22286569"

credit:
  observed_by: "LIGO, Virgo and KAGRA Collaborations"
  measured_by: "LVK parameter estimation (public posterior samples), and our own from public strain with cogwheel (Roulet and others)"
  found_by: "Lara (@purrcateth), with analysis run by Claude (Anthropic)"

data:
  survey: "LIGO-Virgo-KAGRA O1-O4c"
  release: "GWTC-2.1, GWTC-3, GWTC-4.1, GWTC-5.0, GWTC-6.0"
  usage_rules: "CC BY 4.0 (GWOSC and the LVK releases on Zenodo)"

known_check:
  date: "2026-12-28"
  sources:
    - "GWTC-6.0 catalogue, arXiv:2612.23563 (flags GW250813 and GW250818)"
    - "LVK paper on GW241011 and GW241110, arXiv:2510.26931 (GW241110 already reported as anti-aligned)"
    - "Tenorio and Gerosa, arXiv:2601.02467 (the most anti-aligned event of a catalogue is often a lucky one)"
    - "He and others, arXiv:2607.04663, Plunkett and others, arXiv:2601.07908, Gibson and others, arXiv:2608.24822 (GW241110 and GW241127 as possible children of earlier mergers)"
    - "LVK population papers, arXiv:2605.27226 and arXiv:2612.23189, and Flanagan and others, arXiv:2606.14472 and arXiv:2607.00565 (how spins change with mass)"
    - "Xu and others, arXiv:2512.19513 (GW230723 already seen with a second, heavier story)"
    - "Olsen and others, arXiv:2106.13821 (a heavy signal that can be told in two ways), Hoy and others, arXiv:2606.31304 (a glitch that passes for a heavy pair with spins against its orbit)"
    - "Skydex: gaia-dr4-black-holes-disfavour-pulsar-velocity-natal-kicks by Varun Mathur (share of GWTC-6 pairs below -0.1), gwtc-6-weak-triggers-four-pipelines by Haden Wasserbaech (weak O4c triggers)"
  result: "LVK had already reported GW241110 as anti-aligned and flagged GW250813 and GW250818. The link between spin and mass is published. New here: an independent measurement of all seven from raw strain, a control with 1,000 ordinary mergers in the same recording, spins for the faint signals that LVK left unmeasured, a small search of our own, and a bet that future mergers can settle."

reported_to: "not yet"
---


## Plain-language summary
Black holes that circle each other also spin, and most pairs spin roughly the way they circle, like a ballroom where everyone turns together. Seven pairs in the public catalogue seem to turn against the room, a hint that they met as strangers in a crowded star cluster, so we went back to the raw recordings and tried to talk each of them out of it.

## Introduction
The most backwards of 297 noisy measurements is often just the luckiest one ([Tenorio and Gerosa 2026](https://arxiv.org/abs/2601.02467)). So we asked whether the strongest case, GW241110, survives a fresh measurement from the raw strain, whether the other six do, and whether more hide among signals too faint for LVK to publish spins.

## Methods
We measured GW241110 with a program written outside LVK ([cogwheel](https://github.com/jroulet/cogwheel)), our own noise estimate and our own sampler, after it had read back 18 of 20 hidden fakes. The control: 1,000 ordinary mergers hidden in the same 68 minutes. The other six got the same measurement, plus glitch checks, muted notes, other waveforms and LVK's two crowd models. Then came 82 half-heard signals, next to 50 fakes and 40 pieces of noise, and a small search of our own that listens without LVK's lists.

## Results
| Merger (suns) | LVK, % backwards | Ours | Ours, with LVK's noise curve | Grade |
|---|---|---|---|---|
| GW241110 (16 + 8) | 98.8 | 98.9 | 99.1 | strong |
| GW241127 (58 + 26) | 98.3 | 99.4 | 98.0 | leaning |
| GW250818 (19 + 9) | 93 | 96 | 94 | leaning |
| GW230723 (17 + 11) | 93 | 75 | 81 | leaning |
| GW250813 (34 + 29) | 98.5 | 99.0 | 99.0 | open |
| GW240920 (23 + 13) | 80 | 90 | 82 | open |
| GW241225 (59 + 36) | 91 | 77 | 88 | open |

GW241110 holds: chi_eff -0.32 (-0.51 to -0.07), and only 3 of the 1,000 ordinary mergers look as backwards. We agree with LVK on three of the other six. GW241225 and GW240920 differ because we judge the background noise differently. GW230723 has two stories: a pair that leans backwards, or a wobbling one, seen from the side, that mostly spins forwards ([Xu and others](https://arxiv.org/abs/2512.19513) saw it first). We give that second story 29%. None of the 82 joins the list. GW240408 nearly did, at 99% backwards, until we found two faults in our program and saw that only one LIGO detector really hears it.

![Two detectors, two witnesses. A real merger rings in both. GW240408 is one hard swing in Hanford](findings/assets/rebels-wrong-way-black-holes/witness.webp)

## Discussion
GW241110 can still be luck. In a catalogue without a single backwards pair, the best of 297 would look this strong 54% of the time. Nearly all its evidence sits above 160 Hz, where a pair like this one shows its spin. The crowd matters: GW250813 is 99% backwards on its own and 29% in our harshest crowd. Calibration uncertainty is left out for six of the seven, and no specialist has reviewed this. The decisive test is coming: of the next 150 mergers between 20 and 45 suns, one LVK model expects about 4 clearly backwards, the other about 15. Count them, and you'll know which crowd GW250813 belongs to.
