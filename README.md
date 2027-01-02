# Poetic Astrophysics

Research notes, trackers and experiments on the universe's quieter, stranger corners, by Lara.

This is an independent research and art project about merging black holes. It uses only public data from the LIGO, Virgo and KAGRA detectors.

The main question is whether **the same black hole merger has been heard twice**. If a galaxy lies between a merger and Earth, its gravity can split the signal into two copies that arrive days or months apart. No such pair has ever been confirmed.

## Four sub-projects

| Sub-project | What it asks | What we aim for | Where it stands |
|---|---|---|---|
| **[Kinship](kinship/README.md)** | Has any merger reached us twice, and which mergers resemble no other? | The first confirmed pair of lensed signals, and a map of how every known merger relates to the others. | 61,075 pairs among 350 mergers compared, then 60,827 more with signals that LIGO, Virgo and KAGRA only half-heard. No lensed pair found. The strongest lead, GW250906 and GW250917, was tested in depth and retired: the recordings point to two different mergers. [Vetting](kinship/VETTING.md) · [Faint copies](kinship/FAINT.md) · [Results](kinship/RESULTS.md) · [Validation](kinship/GATE0.md) |
| **[Rebels](rebels/README.md)** | Which black holes spin against their orbit? | To read where a pair formed from the way it spins. | 7 of 297 appear to. Noise alone would fake four to six, so we measured all seven again ourselves, from the raw recordings. None looks like a glitch, and only GW241110 stays backwards in every test. Three are leaning and three are open. GW241110 is a strong candidate, not proof: with 297 mergers to choose from, an ordinary one would look like it about half the time. Another 82 half-heard signals held no new one. [Findings](rebels/FINDINGS.md) |
| **[Portraits](mergers/portraits/README.md)** | What did the detectors record? | A public home where anyone can explore real mergers by eye and by ear. | An image, a sound and the measurements of each of the 68 mergers in the GWTC-6.0 parameter release. [All 68 at a glance](mergers/portraits/atlas/contact.png) |
| **[Research tracker](black-holes/BLACKHOLE_HUNTERS_RESEARCHERS_UPDATES.md)** | Who is finding black holes, and how strong is the evidence? | A shared memory for a fast-moving field. | Updated every morning, with each claim on a confidence ladder from "signal" to "accepted". |

They feed each other. Portraits provides the recordings, Kinship compares every merger with every other, Rebels asks where they came from, and the tracker connects the work to what others are finding. With the findings, we will build cultural and artistic media artifacts.

![Detector images of the 68 mergers in the signal archive](mergers/portraits/atlas/contact.png)

## How the twin search in Kinship was checked

- **Known results first.** It reproduces the pair scores that LIGO, Virgo and KAGRA published for an earlier run: rank correlation 0.95, and 9 of their 10 highest pairs in our top 10.
- **Simulated twins.** It recovers 51% of equally bright fake twins at a 1% false-alarm rate, and 24% when the second signal is half as bright.
- **Rules set in advance.** The thresholds were [recorded here](https://github.com/larapurrcat/Poetic-Astrophysics/commit/214f21d47fd01e13a1378d0d1b6457392438faf9) before the full results were added.
- **The best lead was put on trial.** The rules were written before the checks ran, and the lead did not pass. [The four checks](kinship/VETTING.md)
- **Half-heard signals too.** A second copy can be too faint for the main catalog. We looked for one around the 62 mergers whose twin could be proven, again with rules set in advance, and found none. A mistake we made on the way is described in [the write-up](kinship/FAINT.md).
- **Null results included.** 170 pairs pass the first threshold and about 150 would by chance, so there is no overall excess. [All 61,075 scores](kinship/data/pairs_all.csv) are published.

## Limits

- No lensed pair has been found. The strongest lead was retired, and no other pair comes close to even odds of being lensed.
- No professional astronomer has reviewed this work yet.
- Lara leads the project. Claude, an AI system by Anthropic, writes and runs the analysis code.

## Reproduce it

Each folder's README lists its scripts and data sources. The large measurement files are not stored here. The scripts download them again from the public releases.

## More on the research tracker

- Notion version: [Blackhole Hunters/Researchers Updates](https://app.notion.com/p/43888ce6b33381b3a3faeb554cabfc37)
- Data: [`tracker.json`](black-holes/data/tracker.json), [`tracker.csv`](black-holes/data/tracker.csv)
- How it is updated: [`UPDATE_PROCEDURE.md`](black-holes/UPDATE_PROCEDURE.md) · history: [`CHANGELOG.md`](black-holes/CHANGELOG.md)

## Data credits

LIGO Scientific Collaboration, Virgo Collaboration and KAGRA Collaboration, through [GWOSC](https://gwosc.org) and Zenodo. Each folder lists the exact releases it uses. Please credit them if you reuse anything here.
