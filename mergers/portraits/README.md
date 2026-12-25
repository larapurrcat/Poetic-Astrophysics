# Portraits: the new O4c black hole mergers, one by one

A public atlas of every merger in **GWTC-6** (LIGO-Virgo-KAGRA's O4c run, Jan–Nov 2025,
released Dec 2026): for each event, its real sound, its real image and its numbers.
68 events in total (67 binary black holes + 1 neutron star–black hole, GW250206_212530).

Status: **step 1, neutral extraction: done for all 68** (no artistic choices yet). See `atlas/contact.png` for all Q-scans at a glance.
the final atlas will be designed on top of these raw portraits.

## What each portrait holds
| File | What it is |
| --- | --- |
| `<event>_real.wav` | 8 s of the real detector strain around the merger, whitened and band-passed 20–500 Hz, real speed. Nothing synthesized. |
| `<event>_qscan.png` | Q-transform (time–frequency image) of the loudest detector, window sized to show the chirp from ~30 Hz: the chirp as the detector saw it. |
| `<event>.json` | Masses, spins, distance, redshift, SNR (medians + 90% bounds), detectors with data, refined merger time. |

## Data sources
- Parameters: LVK GWTC-6.0 PE data release, PESummary table, [Zenodo 24406113](https://zenodo.org/records/24406113) (`data/gwtc6_o4c_params.csv`).
  Analysis used per event: `Mixed` if present, else `SEOBNRv5PHM` (Bilby).
- Strain: [GWOSC](https://gwosc.org) open data, 4 kHz, via `gwpy.TimeSeries.fetch_open_data`.

## Pipeline
1. `scripts/01_params.py` – parameter table from the PESummary table.
2. `scripts/02_fetch_strain.py` – download H1/L1/V1 strain (64 s before to 32 s after), with retries.
3. `scripts/03_portrait.py` – whiten, find the merger, write wav + Q-scan + json.

Please credit LIGO, Virgo and KAGRA and GWOSC when you reuse this data.
