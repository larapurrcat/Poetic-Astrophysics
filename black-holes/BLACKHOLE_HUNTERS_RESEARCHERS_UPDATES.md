# 🕳️ Blackhole Hunters/Researchers Updates

> *Stars torn apart, wobbles around nothing, ripples in spacetime.*
> A living map of black hole research, made by AI hunters and classic astronomers alike.

_Last rebuilt: 2026-12-18 · 33 entries_

📓 **Notion version:** [Blackhole Hunters/Researchers Updates on Notion](https://app.notion.com/p/43888ce6b33381b3a3faeb554cabfc37) (same entries, filterable by rung, object and AI use).

## The confidence ladder

Every claim climbs these rungs. AI makes rung 1 almost free; the real work is climbing, or knocking claims off.

| Rung | Meaning |
|---|---|
| ⚪ 1 Signal | Something odd in the data, like a star wobbling around nothing visible. |
| 🟡 2 Candidate | Survives basic checks and gets posted (X, Skydex, arXiv). |
| 🟠 3 Survived kill tests | People tried to explain it away (two normal stars, stripped star, Gaia scanning-law alias, blends) and failed. |
| 🔵 4 Independently confirmed | Someone else, ideally with different data, sees the same thing. |
| 🟢 5 Accepted | Peer-reviewed and nobody has broken it. |
| 🔴 Retracted | Fell off the ladder. Still worth keeping: failures teach the most. |
| 🟤 Method test | Tests a workflow or tool, not a single object. |
| 🟣 Theory / model | A prediction or model, not a detection. Sits beside the ladder until observations test it. |

## At a glance

**By rung:** 🟢 5 Accepted: 7 · 🔵 4 Independently confirmed: 4 · 🟠 3 Survived kill tests: 4 · 🟡 2 Candidate: 6 · 🟤 Method test: 9 · 🟣 Theory / model: 2 · 🔴 Retracted: 1

**By AI use:** Not stated: 11 · Classic ML: 8 · No AI: 8 · LLM / agent swarm: 6

## 🟢 5 Accepted

| ID | Finding | Who | Object | AI | Posted | Next test | Links |
|---|---|---|---|---|---|---|---|
| BH-024 | **GWTC-6.0: LIGO-Virgo-KAGRA close out O4 with 100 new merger candidates (490 total)**<br>Final catalogue of the fourth observing run. 100 new candidates from O4c, source properties for 67, all consistent with binary black holes; component masses 7.2 to 81 Msun. GW250207_115645 (SNR 68.9) is the second-loudest signal ever. Released with a population paper (arXiv 2612.23189, 303 mergers) and full open strain data (arXiv 2612.24172). URI's write-up says the ML tool DINGO produced official LVK measurements for the first time (which catalogue exactly: not verified). | LIGO-Virgo-KAGRA Collaboration (@LIGO) | Gravitational waves | Classic ML | 2026-12-15 | Population studies on the full O4 sample (e.g. hierarchical mergers, see arXiv 2612.23941 which finds tensions with GWTC-5); O5 run. | [source](https://arxiv.org/abs/2612.23563) · [paper/more](https://www.uri.edu/news/2026/12/black-hole-detection-now-reaching-deep-space-for-uri-researchers/) |
| BH-002 | **Agent swarm independently re-derives Gaia BH27, the nearest known black hole**<br>25 years of archive data (SDSS, Pan-STARRS1, DECam, ZTF) match the predicted orbit. Mass 9.2 vs 8.9 Msun in the original paper. A blind DR4 white-dwarf search returned BH27 as the only hit. | Varun Mathur (shared by Igor Carron) (@varun_mathur) | Method / replication | LLM / agent swarm | 2026-12-12 | None for the black hole itself. Open item: peer review of the 9.2 Msun re-estimate. | [source](https://x.com/IgorCarron/status/2131458729493373384) · [paper/more](https://arxiv.org/abs/2612.05617) |
| BH-011 | **Gaia BH27: the nearest known black hole (~129 pc)**<br>~8.9 Msun with a magnetic, carbon-rich white dwarf on a 16.3-year orbit. A 21.7-minute white dwarf spin from ZTF cross-checks the orbit size. | Kareem El-Badry | Dormant BH binary | No AI | 2026-12-03 | Peer review of the white dwarf merger origin. | [source](https://arxiv.org/abs/2612.05617) |
| BH-009 | **Gaia DR4: Dormant black holes discovered in binaries**<br>26 high-confidence dormant black holes, 23 new. Masses mostly under 20 Msun, one new ~37 Msun. Catalogue also lists 29 uncertain and 71 refuted entries. Suggests 100,000+ such binaries in the Milky Way. | Gaia Collaboration (Mazeh, Panuzzo, Holl, El-Badry et al.) (@ESAGaia) | Dormant BH binary | No AI | 2026-12-02 | RV follow-up of the 29 uncertain entries; Gaia DR5. | [source](https://arxiv.org/abs/2612.04279) · [paper/more](https://www.esa.int/Science_Exploration/Space_Science/Gaia/Gaia_discovers_a_new_family_of_black_holes) |
| BH-010 | **Gaia BH21: ~10 Msun black hole with a white dwarf companion, ~650 light-years away**<br>Briefly the nearest known black hole; first BH unambiguously paired with a white dwarf. | ESA / Gaia Collaboration (@ESAGaia) | Dormant BH binary | No AI | 2026-12-02 | Formation puzzle: how did a BH + white dwarf pair survive? | [source](https://www.techlicious.com/blog/closest-known-black-hole-earth-gaia-bh21-white-dwarf/) · [paper/more](https://sciencenews.org/article/gaia-spotted-26-hidden-black-holes-star) |
| BH-013 | **oMEGACat BH-2: first stellar-mass black hole in Omega Centauri**<br>~4.5 Msun with a 0.78 Msun star, from 20+ years of Hubble wobbles refined by Webb. | Matthew Whitaker, Anil Seth (Univ. of Utah) et al. | Dormant BH binary | No AI | 2026-07-13 | Find more of the predicted ~10,000 cluster black holes. | [source](https://science.nasa.gov/missions/hubble/nasas-hubble-discovers-first-of-star-clusters-missing-black-holes/) · [paper/more](https://doi.org/10.3847/2041-8213/ae7a5c) |
| BH-015 | **GWTC-5.0: 161 new black hole mergers from LIGO-Virgo-KAGRA O4b**<br>390 candidates total. GW250114 is the loudest signal ever (SNR 77), used to test Hawking's area law; GW241011 and GW241110 are the best evidence for hierarchical mergers. | LIGO-Virgo-KAGRA Collaboration (@LIGO) | Gravitational waves | Classic ML | 2026-05 (approx.) | Superseded as the latest catalogue by GWTC-6.0 (BH-024). Open: hierarchical merger population tests (arXiv 2612.23941 finds tensions with the simplest scenario). | [source](https://ligo.org/science-summaries/o4b_catalog_omnibus/) · [paper/more](https://dcc.ligo.org/LIGO-P2600152/public/) |

## 🔵 4 Independently confirmed

| ID | Finding | Who | Object | AI | Posted | Next test | Links |
|---|---|---|---|---|---|---|---|
| BH-025 | **MG B2016+112: closest pair of supermassive black holes in the early universe**<br>Two actively feeding supermassive black holes 570 light-years apart, seen 11.8 billion light-years away (about 2 billion years after the Big Bang). A gravitational lens magnifies them. Chandra X-rays and VLT/MUSE spectra, two coordinated papers (arXiv 2609.38590, 2609.31826; ApJ and ApJL). Not yet gravitationally bound; may merge later. | Daniel Schwartz (CfA, Chandra paper); Julia Sisk-Reynes and Jianghao Huyan (MUSE paper) | Supermassive BH pair | No AI | 2026-12-13 | Deeper imaging to measure whether the pair is bound and how fast it is sinking; radio VLBI of both nuclei. | [source](https://www.sciencedaily.com/releases/2026/12/261209235644.htm) · [paper/more](https://discover.swns.com/2026/12/nasa-telescope-reveals-record-breaking-pair-of-supermassive-black-holes/) |
| BH-012 | **Reassessing Gaia DR4 dormant BH candidates with independent radial velocities**<br>2,822 Gaia RVS epochs + 438 archival spectra for 37 targets. Confirms several orbits (BHOI-042, 043, 098, 109), flags dilution in BHOI-107, re-weighs Gaia BH6 at ~9.4 Msun. | Qian-Yu An, Wei-Min Gu et al. | Dormant BH binary | No AI | 2026-12-06 | Same treatment for remaining uncertain candidates. | [source](https://arxiv.org/abs/2612.09953) |
| BH-016 | **Independent AI re-imaging confirms the 2019 M87* black hole image (GenDIReCT)**<br>Almost identical ring size and shape. Published in Nature. | Samuel Lai, Nithyanandan Thyagarajan, Ivy Wong, Foivos Diakogiannis (CSIRO) | Event horizon imaging | Classic ML | 2026-11-12 | Apply to Sgr A* and new EHT campaigns. | [source](https://www.csiro.au/en/news/all/news/2026/november/confirm-black-hole) · [paper/more](https://www.nature.com/articles/s41586-026-11241-9) |
| BH-007 | **TDE 2025abcr: a wandering supermassive black hole shredding a star ~30,000 light-years from its galaxy's center**<br>~1 million Msun black hole found by an ML classifier that only looked at light curves. ApJ Letters. | Robert Stein (UMD / NASA Goddard) et al. | Tidal disruption event | Classic ML | 2026-07-28 | Is the off-center black hole left over from a past galaxy merger? | [source](https://www.eurekalert.org/news-releases/1137732) · [paper/more](https://doi.org/10.3847/2041-8213/ae77f3) |

## 🟠 3 Survived kill tests

| ID | Finding | Who | Object | AI | Posted | Next test | Links |
|---|---|---|---|---|---|---|---|
| BH-001 | **Gaia-BHOI-059: a young hot B star orbiting a probable 8.5-solar-mass black hole**<br>ESA had it as only an 'uncertain' candidate; first published case that it is probable. Passed the tests that killed LB-1 and HR 6819: normal surface gravity, normal C/N, no emission lines, wobble too large for a stripped star. | Varun Mathur (independent researcher) (@varun_mathur) | Dormant BH binary | LLM / agent swarm | 2026-12-13 | Radial-velocity spectra across the full 141.6-day orbit from an independent team, then Gaia DR5 astrometry. | [source](https://x.com/varun_mathur/status/2132860943138775200) · [paper/more](https://arxiv.org/abs/2612.21116) |
| BH-030 | **Izanamisia: an isolated black hole weighed by Gaia DR4 microlensing (GaiaDR4-ULENS-0826)**<br>A lone black hole with no companion star, found because it bent the light of a background star. 5.44 (+0.82/-0.70) solar masses; the authors call it the second isolated black hole with a measured mass after OB110462. Out of 28 dark-lens candidates: 1 golden, 3 silver (8.5-13.1 Msun, neutron star not ruled out), 4 bronze (1.9-4.9 Msun). | Zofia Kaczmarek, Łukasz Wyrzykowski, Mauritz Wicker, Katarzyna Kruszyńska, Krzysztof A. Rybicki | Isolated BH (microlensing) | Not stated | 2026-12 (approx., early December) | Independent team refits the Gaia DR4 + ground photometry; high-resolution imaging years later to check that no luminous lens appears. Silver candidates need better parallaxes. | [source](https://arxiv.org/abs/2612.06217) · [paper/more](https://arxiv.org/pdf/2612.06217) |
| BH-014 | **Improved constraints on the intermediate-mass black hole in Omega Centauri**<br>Expanded sample of fast-moving stars that the central black hole must be holding on to. | See paper (follow-up to Haberle et al. 2024) | Intermediate-mass BH | Not stated | 2026-12 (approx.) | More high-velocity stars; radio/X-ray accretion signal. | [source](https://arxiv.org/abs/2612.17784) · [paper/more](https://www.aip.de/en/news/black-hole-omega-centauri/) |
| BH-019 | **MoM-BH*-1: a 'black hole star' at cosmic dawn**<br>Solar-system-sized gas cocoon powered by a ~100,000 Msun black hole; may explain JWST's little red dots. Nature. | Rohan Naidu (MIT) et al. | Early-universe BH | Not stated | 2026-08-12 | Are all little red dots like this? | [source](https://news.mit.edu/2026/astronomers-discover-brand-new-type-astrophysical-object-black-hole-star-0812) · [paper/more](https://www.nature.com/articles/s41586-026-10846-4) |

## 🟡 2 Candidate

| ID | Finding | Who | Object | AI | Posted | Next test | Links |
|---|---|---|---|---|---|---|---|
| BH-027 | **Eccentric black hole mergers, or detector noise? Two papers test GW200129 and GW191204**<br>Pompili et al. argue GW200129's eccentric-orbit reading survives even after modelling a known detector glitch (arXiv 2612.24350). Razkin-Zufiaur et al. ask whether noise could fake the eccentricity claimed for GW191204_171526 (arXiv 2612.25082). Eccentric orbits would point to black holes paired up in crowded star clusters. Details from the arXiv listing; abstract pages not re-read today. | Lorenzo Pompili et al.; Unai Razkin-Zufiaur et al. | Gravitational waves | Not stated | 2026-12-16 (approx.) | An eccentric signal in O4/O5 data that is loud and glitch-free, analysed by independent waveform families. | [source](https://arxiv.org/abs/2612.24350) · [paper/more](https://arxiv.org/abs/2612.25082) |
| BH-031 | **A 3D atlas of the binary black hole population after GWTC-5**<br>Model-light map of merging black holes over the two masses and effective spin. Finds an emerging overdensity of unequal-mass pairs near (30, 10) Msun, aligned spins for the ~10 Msun peak, and spin spread consistent with hierarchical mergers. Reweighted samples released on Zenodo. | Thomas Dent, Jam Sadiq, Ana Lorenzo-Medina, Juan Calderon Bustillo, Andrew Lundgren | Gravitational waves | No AI | 2026-12-16 | Does the (30, 10) Msun overdensity survive with the larger GWTC-6.0 sample (BH-024)? | [source](https://arxiv.org/abs/2612.27030) |
| BH-006 | **A mass-gap black hole candidate in a 63-day binary (Gaia DR4 5880159842877908352)**<br>0.68 Msun giant with a ~4.6 Msun dark companion. Two fast-spinning stars remain a possible impostor. | Zhuofu Li | Mass-gap BH | Not stated | 2026-12-14 | Phase-resolved blue-optical spectroscopy. | [source](https://arxiv.org/abs/2612.23196) |
| BH-032 | **AT2021mhg: a star partly eaten twice? Repeating partial tidal disruption candidate**<br>A second flare ~695 days after the first suggests the same star lost part of itself on two passes. Prediction: the next flare around February 2027, a clean, dated test. Details read from the arcxiv.org mirror; arXiv abstract page not verified today (rate-limited). | XueGuang Zhang | Tidal disruption event | Not stated | 2026-12-02 | A third flare near February 2027 in ZTF/ATLAS/Rubin light curves (anyone can check public photometry). | [source](https://arxiv.org/abs/2612.03286) · [paper/more](https://arcxiv.org/abs/2612.03286) |
| BH-022 | **Host-agnostic TDE classification with a Probabilistic Random Forest**<br>TDE vs supernova vs AGN from ZTF light curves only; 11 new TDE candidates. | Vysakh Anilkumar, Sjoert van Velzen, Marek Kowalski, Simeon Reusch | Tidal disruption event | Classic ML | 2026-07 (approx.) | Spectra of the 11 new candidates (check TNS). | [source](https://arxiv.org/abs/2607.28510) · [paper/more](https://doi.org/10.5281/zenodo.21628415) |
| BH-020 | **The Little Red Dots are direct collapse black holes**<br>Argues JWST's compact red sources are black holes born heavy from collapsing gas clouds. | See paper (arXiv 2601.14368) | Early-universe BH | Not stated | 2026-01 (approx.) | Observations separating direct-collapse vs black hole star models. | [source](https://ui.adsabs.harvard.edu/abs/2026arXiv260114368P/abstract) · [paper/more](https://www.space.com/astronomy/black-holes/are-mysterious-little-red-dots-discovered-by-the-james-webb-space-telescope-actually-nurseries-for-direct-collapse-black-holes) |

## 🟤 Method test

| ID | Finding | Who | Object | AI | Posted | Next test | Links |
|---|---|---|---|---|---|---|---|
| BH-028 | **Neutron stars or primordial black holes? Testing a sub-solar-mass merger candidate**<br>A Bayesian test of what the strain data of a sub-solar-mass binary candidate can say: neutron stars (tidal effects) or primordial black holes (none). Anything below one solar mass that merges like a black hole would be a smoking gun for Big Bang black holes (links to BH-023). Details from the arXiv listing; abstract page not re-read today (candidate name not verified). | Prashant Thakur et al. | Primordial BH / theory | Not stated | 2026-12-16 (approx.) | A confident sub-solar detection with a false-alarm rate low enough to stand on its own. Rubin found no optical counterpart for sub-solar candidate S251112cm (BH-033, arXiv 2612.27087). | [source](https://arxiv.org/abs/2612.24744) · [paper/more](https://arxiv.org/abs/2612.27087) |
| BH-033 | **Rubin follow-up of sub-solar-mass merger candidate S251112cm finds no light**<br>Rubin imaged ~35% of the sky map from two days after the merger; ~8.7 million difference detections filtered to ~70 + 9 candidates, none plausible. Rules out 45-75% of kilonova models in the covered area. A dark merger fits primordial black holes (BH-023, BH-028) but is not proof: most of the sky map was not covered. | Shreya Anand et al. (Rubin Observatory team) | Primordial BH / theory | Not stated | 2026-12-16 | LVK significance and source classification of S251112cm; deeper coverage of the rest of the sky map. | [source](https://arxiv.org/abs/2612.27087) |
| BH-004 | **Far El swarm update: 57 entries, 16 withdrawn after audit**<br>6 passed independent Skydex review; withdrawals due to blends, active binaries, bad redshifts. The one Gaia black hole candidate was refuted. | Far El (@far__el) | Method / replication | LLM / agent swarm | 2026-12-14 | Track which of the 6 survivors reach rung 4 with outside follow-up. | [source](https://x.com/far__el/status/2132489308888293458) · [paper/more](https://skydex.org/) |
| BH-008 | **Retraining tdescore on public data + TDE search in the Hubble Catalog of Variables**<br>Open-data version of Stein's classifier (ZTF Bright Transient Survey + TNS labels); upper limits on TDEs in Hubble's catalog and ranked candidate lists. | Jake Bertellotti | Tidal disruption event | Classic ML | 2026-12-13 | Spectra or X-ray follow-up of top-ranked candidates. | [source](https://github.com/JakeBertellotti/hcv-tde-search) · [paper/more](https://github.com/robertdstein/tdescore) |
| BH-026 | **Blind Gaia DR4 sweep of 31,509 white dwarfs finds no new black hole (a null result)**<br>Varun Mathur's swarm fitted Gaia DR4 epoch astrometry for dark companions around 31,509 white-dwarf candidates. Only 765 had clean enough data; the only black-hole-mass orbit recovered was the known Gaia BH21. Keeps the upper limit on BH + white dwarf pairs at under 4.3e-4 per white dwarf (8-110 yr orbits). Zenodo preprint, not peer reviewed. | Varun Mathur (independent researcher) (@varun_mathur) | Method / replication | LLM / agent swarm | 2026-12-11 | Independent rerun of the same sweep (it is fully public); Gaia DR5 extends the time baseline. | [source](https://doi.org/10.5281/zenodo.25104152) · [paper/more](https://globalresearchspace.com/space?star=W7250337506) |
| BH-005 | **Show HN: My Claude searched Gaia's DR4 blind and matched its black-hole picks**<br>Claude locked a search plan before the release, ran it on release day; its 11 leads lined up with ESA's candidates. Only partly blind. | drgath (Hacker News user) | Method / replication | LLM / agent swarm | 2026-12-02 | A truly blind rerun against a list published afterwards (Gaia DR5 or an independent RV survey). | [source](https://news.ycombinator.com/item?id=50736008) · [paper/more](https://claude.ai/artifact/RAKy5sXP9HeKv79A45XRfY) |
| BH-017 | **EHT: from years to months, a first-look M87* image from four minutes of data**<br>April 2026 campaign; black hole imaging becomes a monitoring tool. | Event Horizon Telescope Collaboration (@ehtelescope) | Event horizon imaging | No AI | 2026-11-19 | Full validated 2026 campaign images. | [source](https://iram-institute.org/newsroom/general/from-years-to-months-a-new-era-for-black-hole-imaging/) · [paper/more](https://iopscience.iop.org/article/10.3847/2515-5172/aebd91) |
| BH-021 | **Geodesic-informed neural network tests Sgr A* spacetime with star S2**<br>No deviation from general relativity; mass ~4.3 million Msun. | Prajwal Hassan Puttasiddappa, Dennis Fremstad et al. (Univ. of Oslo) | Galactic center | Classic ML | 2026-11-18 | Add GRAVITY 2017+ data. | [source](https://arxiv.org/abs/2611.24370) · [paper/more](https://www.bioscience.com.pk/en/subject/astronomy/geodesic-informed-neural-networks-for-testing-spacetimes-with-s2) |
| BH-018 | **CNN extraction of the n=1 photon ring of black holes**<br>Works on clean simulations, struggles on realistic ones. | Courtney Duong, Frank Myhre, Joseph R. Farah (UC Santa Barbara) | Event horizon imaging | Classic ML | 2026-10-17 | Training with realistic BHEX noise. | [source](https://arxiv.org/abs/2609.25344) · [paper/more](https://astrobites.org/2026/10/17/photon-ring-cnn/) |

## 🟣 Theory / model

| ID | Finding | Who | Object | AI | Posted | Next test | Links |
|---|---|---|---|---|---|---|---|
| BH-023 | **Dark matter from rotating primordial black holes: extended mass distributions and superradiance**<br>Theory: tiny black holes born in the first moments of the universe evaporate (Hawking radiation) before the first elements form, and spinning ones can also build dark matter clouds around themselves (superradiance). Modelling a realistic spread of masses instead of one mass changes the predicted dark matter amount by several orders of magnitude. | Valentina De Romeri, Anish Ghoshal, Agnese Tolino (@ahepgroup (shared it; link to authors not verified)) | Primordial BH / theory | Not stated | 2026-12-15 | Not an observation, so it can't climb the ladder directly. Testable only indirectly: dark matter abundance, gravitational-wave background, BBN limits. | [source](https://x.com/ahepgroup/status/2133134208793026646) · [paper/more](https://arxiv.org/abs/2612.24653) |
| BH-029 | **Matsubara modes of Kerr black holes: horizon decomposition, exact residues, and excitation factors**<br>Pure theory of spinning (Kerr) black holes. A ringing black hole after a merger has a known set of 'notes' (quasinormal modes); this paper works out exact formulas for a second, less-studied family of frequencies tied to the horizon (Matsubara modes) and how strongly each gets excited, as a function of spin. | Hayato Motohashi | Gravitational waves | Not stated | 2026-12-15 | Indirect: whether these modes leave a measurable imprint in black hole ringdown signals from LIGO or future detectors. | [source](https://arxiv.org/abs/2612.24179) |

## 🔴 Retracted

| ID | Finding | Who | Object | AI | Posted | Next test | Links |
|---|---|---|---|---|---|---|---|
| BH-003 | **ELG-27: 2.57-solar-mass mass-gap black hole candidate (RETRACTED)**<br>Sun-like star every 89.6 days, not in Gaia's BH table. Part of 35 objects an autonomous swarm pulled from Roman, Gaia DR4, SPHEREx, DESI, TESS and WISE. | Far El (@far__el) | Mass-gap BH | LLM / agent swarm | 2026-12-12 | Failed at rung 3: refitting raw Gaia DR4 epochs gave a 1,360-day, 0.21 Msun scanning-law alias. | [source](https://x.com/far__el/status/2131720353605132367) · [paper/more](https://x.com/far__el/status/2131865632304160906) |

## Lessons for us

- **BH-001** Pick an ESA 'uncertain' candidate and run the known impostor tests. That is the audit project.
- **BH-002** Replicating a pro result is the best first project.
- **BH-003** Always refit raw epochs before claiming. ELG-29 (neutron star) died the same way.
- **BH-004** Public self-correction builds trust.
- **BH-005** Pre-register your search before you look at the answer key.
- **BH-006** Fresh single-author DR4 candidate; good target to watch or audit.
- **BH-007** A classic-ML path to black holes through transients rather than Gaia orbits.
- **BH-008** Best template for using tdescore without private ZTF data.
- **BH-009** The source catalogue everyone is mining.
- **BH-010** Record lasted one day before BH27.
- **BH-011** Two independent methods agreeing within a few percent.
- **BH-012** The audit project, done by pros on public data.
- **BH-013** Same wobble method inside a dense star cluster.
- **BH-014** IMBHs are the missing-link class.
- **BH-015** AI as a speed-up checked against the slow method. Data public via GWOSC.
- **BH-016** AI as an independent auditor of a famous result.
- **BH-017** Faster images mean black hole movies.
- **BH-018** Test on harder data than you trained on.
- **BH-019** A brand-new class of object.
- **BH-020** Competing explanation; the debate is open.
- **BH-021** Bridge between ML and pure physics.
- **BH-022** Sibling of tdescore with public data.
- **BH-023** A different kind of black hole entirely: hypothetical ones from the Big Bang, used to explain dark matter. Theory papers sit beside the ladder, not on it.
- **BH-024** The whole O4 strain dataset is now public (GWOSC). A beginner can re-analyse a real black hole merger from raw data.
- **BH-025** Two independent instruments (X-ray and optical spectra) agreeing is what lifts a claim above 'candidate'. Lensing is a free natural telescope.
- **BH-026** A clean 'we found nothing' is real science: it recovers the known answer (BH21) and puts a number on how rare these pairs are.
- **BH-027** The classic impostor for a gravitational-wave feature is the detector itself. Same lesson as Gaia's scan-law alias in BH-003.
- **BH-028** Theory (BH-023) meets data here: this is how a hypothetical object gets a real test.
- **BH-029** Black holes 'ring' like bells after a collision. This is the music theory behind that ringing. Shared by Lara.
- **BH-030** Black holes can be found with no partner at all, just by the shadow-play they make on starlight. A whole second Gaia DR4 catalogue to audit.
- **BH-031** A population feature is a claim too: it climbs only when more data keeps it.
- **BH-032** The best claims come with a date: a prediction you can check on a calendar.
- **BH-033** Silence is data: no kilonova removes some neutron star models, but absence of evidence covers only the sky you looked at.

---
Data: [`data/tracker.json`](data/tracker.json) · [`data/tracker.csv`](data/tracker.csv) · Change history: [`CHANGELOG.md`](CHANGELOG.md)
