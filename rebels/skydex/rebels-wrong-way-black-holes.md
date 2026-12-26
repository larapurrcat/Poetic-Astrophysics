---
id: rebels-wrong-way-black-holes
name: "Rebels: two districts of wrong-way spinning black holes"
batch_count: null
short_description: "In public LIGO-Virgo-KAGRA data, merging black holes that spin against their orbit cluster in two mass ranges; GW250813 is the lone rebel outside them"
claim: "Across 297 LVK binary black hole mergers, spins anti-aligned with the orbit (chi_eff < 0) are favoured 16-41:1 over a population with none, and they concentrate at primary masses of 12-20 Msun (~14% of binaries) and above 45 Msun (~26%), while GW250813 (34 Msun) is a robust anti-aligned outlier in the otherwise aligned 20-45 Msun range."
claim_type: new measurement
kind: binary black hole population (gravitational waves)
uat:
  - Gravitational wave astronomy
  - Black holes
  - Astrophysical black holes
moving: false

discoverer: "Lara (@purrcateth)"
discovered_date: "2026-12-21"

viewer: figure

images:
  cutout: null
  figure: "findings/assets/rebels-wrong-way-black-holes/figure.webp"
  figure_caption: "Effective spin (median, 90% range) vs heavier black hole mass for 297 LVK mergers. Blue: the 7 confident wrong-way spinners (odds of chi_eff<0 above 10:1 and P(chi_eff<-0.1)>50%). Shaded: the 12-20 Msun window."

coords:
  ra_deg: null
  dec_deg: null
  epoch_mjd: null

identifiers: ["GW250813_021200", "GW241110_124123", "GW241225_082815", "GW230723_101834", "GW241127_061008", "GW250818_020858", "GW240920_073424"]

summary_rows:
  - label: "events analysed"
    value: "297 BBHs (LVK GWTC-6.0 population list, FAR < 1/yr)"
  - label: "wrong-way vs never wrong-way"
    value: "16-41 : 1"
    dim: "ln BF 2.8-3.7 across fiducial mass assumptions"
  - label: "wrong-way share, m1 12-20 Msun"
    value: "14%"
    dim: "3-30% (90%)"
  - label: "wrong-way share, m1 > 45 Msun"
    value: "26%"
    dim: "7-43% (90%)"
  - label: "wrong-way share, m1 20-45 Msun"
    value: "~1-2%"
  - label: "GW250813 P(chi_eff<0), its own data"
    value: "99%"
    dim: "64-199 : 1 across 5 waveform analyses"
  - label: "GW250813 P(chi_eff<0), judged by its 20-45 Msun neighbours"
    value: "28%"
    dim: "3-65% (90%)"
  - label: "12-20 Msun noise-only test"
    value: "3 rebels vs 0.35 expected"
    dim: "p = 0.008 (about 0.03 after 4-window look-elsewhere)"

viewer_data: {}

reproduce:
  command: "python3 findings/code/rebels-wrong-way-black-holes/census.py SAMPLES_DIR ChiEffMixture_VarCut1.h5 OUT pdet_chi.npz && python3 findings/code/rebels-wrong-way-black-holes/sel_fit.py OUT/chi_eff_likelihoods.npz INJECTIONS.hdf OUT"
  files:
    - path: findings/code/rebels-wrong-way-black-holes/fetch_samples.py
      label: Pull the 297 posterior tables from Zenodo (ranged reads)
    - path: findings/code/rebels-wrong-way-black-holes/census.py
      label: Per-event wrong-way odds, population-informed odds, noise-only null test
    - path: findings/code/rebels-wrong-way-black-holes/sel_fit.py
      label: Selection-aware, mass-dependent population fit (nested sampling)
    - path: findings/code/rebels-wrong-way-black-holes/census.csv
      label: Per-event results table
    - path: findings/code/rebels-wrong-way-black-holes/sel_fit_results.json
      label: Model evidences and fitted fractions
  repo: "https://github.com/larapurrcat/poetic-astrophysics/tree/claude/project-thread-07meaw/rebels"
  data_inputs: "LVK PE samples: zenodo 6513631, 22685054, 20275769, 20348005, 20348006, 24406113; GWTC-6.0 population release zenodo 25102420 (event list, ChiEffMixture); cumulative O1-O4c sensitivity injections zenodo 22286569; GWOSC strain for GW250813"

credit:
  observed_by: "LIGO, Virgo and KAGRA Collaborations"
  measured_by: "LVK parameter estimation (public posterior samples)"
  found_by: "Lara (@purrcateth), analysis run with Claude (Anthropic)"

data:
  survey: "LIGO-Virgo-KAGRA O1-O4c"
  release: "GWTC-2.1, GWTC-3, GWTC-4.1, GWTC-5.0, GWTC-6.0"
  usage_rules: "CC BY 4.0 (Zenodo / GWOSC); cite LVK catalog and data-release papers"

known_check:
  date: "2026-12-26"
  sources:
    - "LVK GWTC-6.0 catalog summary (flags GW250813 and GW250818, states no detailed study)"
    - "LVK GWTC-6.0 population paper arXiv:2612.23189 and its data release (mass-dependent mixture fraction, regions A-D)"
    - "LVK GW241011/GW241110 paper (GW241110 anti-aligned primary)"
  result: "LVK finds a mass-dependent broad spin component and a 'dearth of anti-aligned spins'; no published per-window wrong-way fraction or dedicated GW250813 study found."

reported_to: "not yet"
---

## Plain-language summary
Most pairs of merging black holes spin roughly the same way as they orbit each other, like dancers turning with the room. Using public LIGO-Virgo-KAGRA data, we find that the ones spinning *against* the orbit are real but live in two "districts": pairs with a 12-20 solar-mass heavier black hole and pairs above 45 solar masses. One event, GW250813, is a confident rebel in the obedient neighbourhood between them.

## Introduction
GWTC-6.0 flagged GW250813 and GW250818 for negative effective spin and said the catalog contains no detailed study of them. We asked how many such "wrong-way" mergers exist across the whole catalogue, how sure we can be, and where they come from.

## Methods
We used the 297 binary black holes and exact analyses from LVK's GWTC-6.0 population event list, built each event's chi_eff likelihood from its public posterior samples, and corrected for detection bias with LVK's cumulative O1-O4c injections (wrong-way spinners are 30-60% harder to detect). We fit a two-group model, aligned pairs (chi_eff >= 0) plus a "messy-spin" group whose share and wrong-way fraction vary across four mass windows, and compared it by Bayesian evidence with versions that allow no wrong-way spins. As a null test, 2000 mock catalogues with no wrong-way spins, each carrying every event's real measurement noise, count how many fake rebels appear.

## Results
| Heavier BH mass | messy-spin share | wrong-way share of all binaries |
|---|---|---|
| < 12 Msun | 4% (0-16%) | ~1% |
| 12-20 Msun | 77% (48-97%) | 14% (3-30%) |
| 20-45 Msun | 8% (3-18%) | ~2% |
| > 45 Msun | 74% (42-97%) | 26% (7-43%) |

Wrong-way spins are favoured 16-41:1 over a messy group that never goes wrong-way. Above 45 Msun the messy group looks fully random, the fingerprint of black holes meeting in dense star clusters. At 12-20 Msun it leans forward (only ~18% of it goes wrong-way), which does not match a simple cluster picture. In the 12-20 window, 3 confident rebels appear where noise alone gives 0.35 (p = 0.008). **GW250813** (34 + 29 Msun) is anti-aligned in all five LVK waveform analyses (64-199:1; heavier black hole tilted past 90 degrees with 84-92% probability; remnant spin 0.63, below the ~0.69 a spin-free pair would give). Its own data put the chance it is wrong-way at 99%; judged through its 20-45 Msun neighbours, where only about 1 in 100 binaries do this, that drops to 28% (3-65%).

## Discussion
The selection correction assumes a fixed fiducial mass and redshift distribution; varying its slope moves the odds between 16:1 and 41:1 and leaves the fractions nearly unchanged. Spin magnitudes for random spins are taken uniform up to 0.99, and the 12-20 Msun window comes from LVK's analysis of the same data, so it is not a fully independent choice. GW250813 is either a genuine dissenter that makes the 20-45 Msun band less uniform than it looks, or the rare fluke expected about once among 149 events. More O4/O5 events in 20-45 Msun, or a dedicated reanalysis of GW250813 with alternative priors, would decide.
