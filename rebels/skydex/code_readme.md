# Rebels: how to check this entry

**In a second, no downloads.** `python3 check.py .` recomputes the numbers of the entry from the small text files in this folder. It needs numpy and nothing else. `what_you_should_see.txt` holds what it prints for us. The top of `check.py` says what is in each file and which script made it.

**From the public data.** You need Python with numpy, scipy, h5py, fsspec, gwpy, bilby, lalsuite and cogwheel-pe. Each script explains its arguments at the top of the file.

| Step | Scripts |
|---|---|
| Download LVK's samples and settings (Zenodo) and the raw strain (gwosc.org) | `list_zenodo_files.py`, `fetch_samples.py`, `pe_config.py`, `fetch_strain.py` |
| Give each of the 297 mergers its chance to spin backwards, and pick the seven | `census.py` |
| Measure a merger's spins ourselves from raw strain | `measure.py`, `rounds.py`, `distances.py` (LVK's assumption about distance), `quick_table.py` (speed only), `split_waves.c` (LVK's exact waves in half the time), `pool.py` (joins runs) |
| Check the measuring program itself | `shortcut_check.py` (its quick calculation against the slow, exact one), `two_stories.py` (a puzzle with a known answer for `rounds.py`), `reference_flip.py` and `reference_note.py` (two traps with heavy pairs) |
| Practice run: 20 fakes with known spins | `practice.py`, `fair.py` |
| False alarm test: 1,000 ordinary mergers in the same recording | `false_alarm_test.py`, `wave_wall.py` |
| One detector and one band of notes at a time, and oval orbits | `one_at_a_time.py`, `oval_test.py` |
| LVK's noise curve in place of ours, detectors slightly out of tune, and how loud the background was near a merger | `out_of_tune.py`, `noise_near.py` |
| Glitches and muted notes | `glitch_check.py`, `mute_test.py` |
| Let the neighbours weigh in, corrected for what the detectors miss | `lvk_gtwou.py`, `pdet_chi.py`, `sel_fit.py`, `crowd_odds.py`, `scorecard.py` |
| How many backwards pairs luck would make | `mirror_universe.py`, and `lottery` in `check.py` |
| The half-heard signals: list, recordings, fakes, verdict | `pick.py`, `recordings.py`, `plant.py`, `judge.py` |
| The bet | `bet.py` |

**Good to know**

- `RULES.md` and `FAINT_RULES.md` were written and pushed before the tests ran. Every later change is dated there, with the reason. Five matter most. Our first way of measuring (nautilus with quick settings) gave answers that were too narrow, and `rounds.py` replaced it. We first described the spins of heavy pairs at a moment when they have all but merged. We let the universe stand still where LVK lets it expand, which pushed far mergers a little forwards. We once threw away the detector that heard a merger best. And the one wave that our program compares everything with turned over for some heavy pairs, which made the only suspect among the half-heard signals look more backwards than it is. The practice run caught the first, the mergers with published answers the next three, and comparing the quick calculation with the slow, exact one the last (`shortcut_check.py`).
- The grades (strong, leaning, open) were chosen after we had seen the numbers. `scorecard.py` says how they work.
- LVK's starting assumptions expect small spins and pull every answer towards zero. We use the same ones. The practice fakes are therefore scored with the spins they were really drawn from (`fair.py`).
- The larger arrays and the full history are in the repository linked from the entry.
