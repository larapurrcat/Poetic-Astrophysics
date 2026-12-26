# Rebels: how to check this entry

**Quick check, no downloads.** `python3 scorecard.py . my_scorecard.csv` rebuilds the scorecard from the result files in this folder.

**Full rerun from the public data.** The scripts need Python with numpy, scipy, h5py, fsspec, matplotlib, gwpy, bilby and lalsuite. Each one explains its arguments at the top of the file. Run them in this order:

1. `list_zenodo_files.py` and `fetch_samples.py` download the posterior samples of every merger (Zenodo). The list of mergers is `06_events.zip` in LVK's population release (Zenodo 25102420). `fetch_strain.py` downloads the detector recordings (gwosc.org).
2. `census.py` gives every merger its chance of a negative effective spin and picks the seven (`census.csv`). `waveform_check.csv` holds the same number for every waveform model.
3. `glitch_check.py` tests the 19 recordings (`glitch_check.json`). `pe_config.py` reads the settings LVK used.
4. `mute_test.py` takes out the notes from 20 to 30 Hz and asks again (`mute_test.json`).
5. `pdet_chi.py` and `sel_fit.py` fit how spins change with mass, corrected for what the detectors miss (Zenodo 22286569). `lvk_gtwou.py` reads LVK's own fit (Zenodo 25102420).
6. `crowd_odds.py` judges each event against its neighbours (`crowd_odds.json`).
7. `mirror_universe.py` counts how many rebels noise alone would fake (`mirror_universe.json`).

**Good to know**

- The grades were chosen after we had seen the numbers: firm is 90% or more in every column but the harshest, leaning is 80% or more, shaky is below that somewhere.
- `mirror_universe.json` gives 5.6 fake rebels per simulated catalogue. Its noise is slightly rougher than the real noise (scatter 0.173 against 0.153). Matching it brings the number down to 2.6, which is why the entry says 3 to 6.
- `fetch_samples.py` thins each merger to 20,000 samples. The published numbers used a random seed that was not saved, so a rerun can differ in the last digit.
- Some arrays are too large for this index. They are in the repository linked from the entry.
