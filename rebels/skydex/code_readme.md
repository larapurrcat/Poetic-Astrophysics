# Rebels: how to check this entry

**In a second, no downloads.** `python3 check.py .` recomputes the numbers of the entry from the small text files in this folder. It needs numpy and nothing else. `what_you_should_see.txt` holds what it prints for us. The top of `check.py` says what is in each file and which script made it.

**From the public data.** You need Python with numpy, scipy, h5py, fsspec, gwpy, bilby, lalsuite and cogwheel-pe. Each script explains its arguments at the top of the file.

| Step | Scripts |
|---|---|
| Download LVK's samples and settings (Zenodo) and the raw strain (gwosc.org) | `list_zenodo_files.py`, `fetch_samples.py`, `pe_config.py`, `fetch_strain.py` |
| Give each of the 297 mergers its chance to spin backwards, and pick the seven | `census.py` |
| Measure a merger's spins ourselves from raw strain | `measure.py`, `rounds.py`, `distances.py` (LVK's assumption about distance), `quick_table.py` (speed only), `split_waves.c` (LVK's exact waves in half the time), `pool.py` (joins runs), `second_look.py` (two measurements of the same merger: which one counts?), `bells.py` (a second kind of net, which gets a map of where to look), `corner.py` (one range of weights at a time), `walk.py` (walkers that draw the map of such a range) |
| Check the measuring program itself | `shortcut_check.py` (its quick calculation against the slow, exact one), `darts.py` (the sum behind every fit, done again from scratch by throwing a million darts), `two_stories.py` (a puzzle with a known answer for `rounds.py`), `window_edge.py` (does an answer lean on the edge of our listening window?), `long_way.py` (400 samples of a run that one of these checks has marked, weighed again with the exact comparison), `tail_check.py` (does it lean on a few lucky throws?), `lvk_samples.py` (LVK's own samples, judged with our estimate of the noise; which mergers have a second story?), `reference_flip.py` and `reference_note.py` (two traps with heavy pairs) |
| Practice run: 20 fakes with known spins | `practice.py`, `fair.py` |
| False alarm test: 1,000 ordinary mergers in the same recording | `false_alarm_test.py`, `wave_wall.py` |
| One detector and one band of notes at a time, and oval orbits | `one_at_a_time.py`, `oval_test.py` |
| LVK's noise curve in place of ours, detectors slightly out of tune, and how loud the background was near a merger | `out_of_tune.py`, `noise_near.py` |
| Glitches and muted notes | `glitch_check.py`, `mute_test.py` |
| Let the neighbours weigh in, corrected for what the detectors miss | `lvk_gtwou.py`, `pdet_chi.py`, `sel_fit.py`, `crowd_odds.py`, `scorecard.py` |
| How many backwards pairs luck would make | `mirror_universe.py`, and `lottery` in `check.py` |
| How many suspects LVK's own two crowds would make | `crowd_test.py` |
| The half-heard signals: list, recordings, fakes, verdict | `pick.py`, `recordings.py`, `plant.py`, `judge.py` |
| The bet | `bet.py` |

**Good to know**

- `RULES.md` and `FAINT_RULES.md` were written and pushed before the tests ran. Every later change is dated there, with the reason. These faults of our own mattered most:
  - Our first way of measuring (nautilus with quick settings) gave answers that were too narrow. `rounds.py` replaced it. The practice run caught it.
  - We described the spins of heavy pairs at a moment when they have all but merged, we let the universe stand still where LVK lets it expand, and once we threw away the detector that heard a merger best. The mergers with published answers caught all three.
  - The one wave that our program compares everything with turned over for some heavy pairs. The first version of `rounds.py` could miss a part of the answer for short, heavy signals. And our window for the moment of the merger was too narrow for the heaviest. Because of these three, two of the half-heard signals (GW240408 and GW240527) looked like rebels at first, and they are none. None of the three touches the seven. Repeating a close call and comparing the quick calculation with the slow, exact one (`shortcut_check.py`) caught them.
  - GW230723 has a second story, a small island of pairs that spin forwards, and our first net all but missed it. Measuring all seven twice caught that. `bells.py` gets a map from LVK's samples first, and its answer for GW230723 is the one that counts.
- `rounds.py` is the second version of our sampler. Heavy half-heard signals come from it. The practice run, the attacks on GW241110 and the light half-heard signals come from the first, which is in the history of the repository. The seven were measured with both (`second_look.py`), and GW230723 and GW240920 a third time with `bells.py`.
- The grades (strong, leaning, open) were chosen after we had seen the numbers. `scorecard.py` says how they work.
- LVK's starting assumptions expect small spins and pull every answer towards zero. We use the same ones. The practice fakes are therefore scored with the spins they were really drawn from (`fair.py`).
- The larger arrays and the full history are in the repository linked from the entry.
