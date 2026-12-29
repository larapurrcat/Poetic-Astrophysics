# Rebels: black holes that spin the "wrong way"

Most merging black hole pairs spin roughly *with* their orbit, like a ballroom where everyone turns the same way.
A few seem to turn *against* it. In gravitational-wave language their effective spin is negative: `chi_eff < 0`.
That is a clue to how a pair met, because partners born together tend to spin alike and strangers do not.

LVK's GWTC-6.0 release (December 2026) flagged two such mergers, GW250813 and GW250818, and said the catalogue
"does not include a detailed study" of them. We asked the whole catalogue which ones lean backwards, and then tried to
break every one of them.

**Answer:** seven of 297 seem to spin backwards, and none looks like a glitch. We measured all seven ourselves from the raw recordings, with a program written
outside LVK. Only **GW241110** stays backwards in every test: 98.8% in LVK's measurement and 98.9% in ours. Three are leaning and three are open. GW241110 is our
strongest candidate, not proof: with 297 mergers to choose from, an ordinary one would look like it about half the time. We also measured 82 half-heard signals without published spins, and found no new rebel among them.

The rules for every test were written down first, and every later change is dated: [RULES.md](RULES.md), [FAINT_RULES.md](FAINT_RULES.md) and [SEARCH_RULES.md](SEARCH_RULES.md).

- [FINDINGS.md](FINDINGS.md): the scorecard, every test, what changed since the first version, and the limits
- [gw250813/PORTRAIT.md](gw250813/PORTRAIT.md): a closer look at the most interesting one
- [skydex/](skydex/): draft of a Skydex entry. **Not submitted.**

![Seven strips of real detector data, one per rebel](skydex/assets/cutout.webp)

*The seven, as recorded: both LIGO detectors added together, the last 0.4 seconds before each merger. Top to bottom:
GW241110, GW241225, GW230723, GW241127, GW250818, GW250813, GW240920.*

## Data (all public, CC BY 4.0)
- **List of mergers:** LVK's GWTC-6.0 population release, Zenodo [25102420](https://zenodo.org/records/25102420) (`06_events.zip`)
- **Posterior samples:** GWTC-2.1 (Zenodo 6513631), GWTC-3 (22685054), GWTC-4.1 (20275769), GWTC-5.0 (20348005, 20348006), GWTC-6.0 (24406113)
- **LVK's population models:** ChiEffMixture and GTwoU, from the same population release
- **What the detectors can and cannot hear:** LVK's simulated signals for O1 to O4c, Zenodo 22286569
- **Detector recordings:** [gwosc.org](https://gwosc.org)

## Code
**All headline numbers in a second:** `python3 code/check.py results/small` (needs numpy, downloads nothing).

| Step | Script |
|---|---|
| Download | `list_zenodo_files.py`, `fetch_samples.py`, `fetch_all_waveforms.py`, `fetch_strain.py` |
| Wrong-way chance of every merger | `census.py`, `waveform_check.py` |
| **Measure a merger's spins ourselves from the raw recordings** | `measure.py`, `rounds.py`, `distances.py` (LVK's assumption about distance), `quick_table.py` (speed), `split_waves.c` (LVK's exact waves in half the time), `pool.py` (joins runs), `second_look.py` (two measurements of the same merger: which one counts?), `bells.py` (a second kind of net, which gets a map of where to look), `corner.py` (one range of weights at a time, for a merger with two stories), `walk.py` (walkers that draw the map of such a range) |
| **Check the measuring program itself** | `shortcut_check.py` (its quick calculation against the slow, exact one), `darts.py` (the sum behind every fit, done again from scratch by throwing a million darts), `two_stories.py` (a puzzle with a known answer for `rounds.py`), `window_edge.py` (does an answer lean on the edge of our listening window?), `long_way.py` (400 samples of a run that one of these checks has marked, weighed again with the exact comparison), `tail_check.py` (does it lean on a few lucky throws?), `lvk_samples.py` (LVK's own samples, judged with our estimate of the noise; which mergers have a second story?), `reference_flip.py` and `reference_note.py` (two traps with heavy pairs) |
| Practice runs with hidden fakes | `practice.py`, `fair.py` |
| Attacks on GW241110: ordinary mergers in the same recording, one detector or band of notes at a time, oval orbits | `wave_wall.py`, `false_alarm_test.py`, `one_at_a_time.py`, `oval_test.py` |
| Whose noise curve, detectors out of tune, how loud the background was | `out_of_tune.py`, `noise_near.py` |
| Glitch check, muted notes, LVK's settings | `glitch_check.py`, `mute_test.py`, `pe_config.py` |
| How spins change with mass | `hier_fit.py` (first pass), `pdet_chi.py` and `sel_fit.py` (corrected for what detectors miss), `lvk_gtwou.py` (LVK's own fit) |
| Judge each rebel against its neighbours | `crowd_odds.py` |
| How many would noise fake? | `mirror_universe.py` |
| How many suspects would LVK's own two crowds make? | `crowd_test.py` |
| The half-heard signals: list, recordings, fakes, verdict | `faint/` |
| Our own search through four days of recordings | `search/` |
| Children of earlier mergers, and the bet for the next observing run | `family.py`, `bet.py` |
| Everything side by side | `scorecard.py`, `make_small.py`, `check.py` |
| Figures | `plot_census.py`, `plot_known.py`, `plot_faint.py`, `plot_witness.py`, `plot_search.py` |
| Turn the recordings into sound | `make_chirps.py`, `roll_call_mp3.py` |
| Build and check the Skydex package | `skydex/pack.py`, `skydex/images/` |

Each script explains its arguments at the top. The sample files are too large for git, so the scripts download them again. `requirements.txt` lists the versions we used.

## Repeat the main measurement
From an empty folder to your own answer for GW241110. The recordings are 330 MB, the last command takes ten to twenty minutes on one core.

```
python3.13 -m venv env && env/bin/pip install cogwheel-pe==1.6.0
gcc -O2 -shared -fPIC -o split_waves.so code/split_waves.c -ldl
env/bin/python -c "from cogwheel import data; data.download_timeseries('GW241110_124123', 'raw/GW241110_124123')"
LD_PRELOAD=$PWD/split_waves.so env/bin/python code/measure.py raw GW241110_124123 1415277701.6666 11.3 mine --fmin 20,30,20 --net 300 --most 15000
```

We followed these four lines ourselves in an empty folder on 28 December 2026. `mine/result.json` then says: chi_eff -0.32 (-0.52 to -0.09), 98.9% backwards, 95% clearly backwards. Another `--seed` throws other dice and moves the last number by a few percent.
Our published answer comes from a longer run (`--net 4000 --most 60000 --seed 7`, an hour): -0.32 (-0.51 to -0.07), 98.9% and 93%.

## Good to know before you compare numbers
- **Two versions of our sampler.** The `rounds.py` you see here is the second one, made on 28 December 2026 for short, heavy signals, where the first could miss a part of the answer ([FAINT_RULES.md](FAINT_RULES.md), 13:00 and 16:05 UTC). For long, light ones
  the two agree in all cases but one (GW230723, see below), and the first gets twice as many good samples out of the same work. So in section 5 of the findings every signal with a chirp mass above 20 suns comes from the second version and every lighter one from the first (`git show 06ec4412:rebels/code/rounds.py`).
  The practice run, the attacks on GW241110 and six of the seven answers in `results/own/` come from the first version too. The seven were measured with both (`results/checks/second_look.json`, written by `second_look.py`).
- **GW230723 comes from `bells.py`**, because its second measurement leaned on a few lucky throws and showed a second story that the first had all but missed ([RULES.md](RULES.md), 28 December, 19:55 to 20:43 UTC). The small island that decides it was weighed once more on its own (`walk.py`, then `bells.py --only` and `corner.py`), and the number held (29 December).
- **LVK's assumption about distance** is built into `measure.py` since then. Before, it was applied at the end (`distances.py`). The two ways give the same answer.
- **GW241127 needs `--as-told`.** It is so loud that it sets off our own check for bangs.
- **`check.py` works with thinned samples**, so that it needs no download. Two of its numbers differ from the text in the last digit: 5.3 fakes made by noise (the full samples give 5.6) and -0.09 for GW241225 (full: -0.10).
- **Our own search** left its lists in `results/search/`. The first answers for the half-heard signals, which the second version replaced, are in `results/faint/first_version/`.
