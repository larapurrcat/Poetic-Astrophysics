# Rebels: black holes that spin the "wrong way"

Most merging black hole pairs spin roughly *with* their orbit, like dancers turning the
same way the whole room is turning. A few seem to spin *against* it. In gravitational-wave
language, their effective spin is negative: `chi_eff < 0`.

LVK's GWTC-6.0 release (Dec 2026) flagged two such events, GW250813 and GW250818, and said
the catalog "does not include a detailed study" of them. This folder asks the follow-up
questions across the whole catalog:

1. **How many** of the 303 well-detected mergers lean wrong-way?
2. **How sure** can we be, given noise, priors and waveform model choices?
3. **What does it say** about where they were born (isolated binaries vs crowded star clusters)?

## Data (all public)
- Event list and PE labels: LVK GWTC-6.0 population release, `06_events/full_spectrum_events.csv`, https://zenodo.org/records/25102420
- Posterior samples: GWTC-2.1 (zenodo 6513631), GWTC-3 (22685054), GWTC-4.1 (20275769), GWTC-5.0 (20348005, 20348006), GWTC-6.0 (24406113)
- Population model: `ChiEffMixture_VarCut1.h5` from zenodo 25102420

## Code
- `code/fetch_samples.py` pulls only the posterior table of each event (ranged HTTP reads), 36 columns, up to 20k samples.
- `code/census.py` per-event wrong-way probabilities (LVK default prior, and reweighted to LVK's own population), plus a noise-only null test.

Shared sample files (too large for git) live in the project's shared folder.
