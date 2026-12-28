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
| **Measure a merger's spins ourselves from the raw recordings** | `measure.py`, `rounds.py`, `distances.py` (LVK's assumption about distance), `quick_table.py` (speed), `split_waves.c` (LVK's exact waves in half the time), `pool.py` (joins runs) |
| **Check the measuring program itself** | `shortcut_check.py` (its quick calculation against the slow, exact one), `two_stories.py` (a puzzle with a known answer for `rounds.py`), `reference_flip.py` and `reference_note.py` (two traps with heavy pairs) |
| Practice runs with hidden fakes | `practice.py`, `fair.py` |
| Attacks on GW241110: ordinary mergers in the same recording, one detector or band of notes at a time, oval orbits | `wave_wall.py`, `false_alarm_test.py`, `one_at_a_time.py`, `oval_test.py` |
| Whose noise curve, detectors out of tune, how loud the background was | `out_of_tune.py`, `noise_near.py` |
| Glitch check, muted notes, LVK's settings | `glitch_check.py`, `mute_test.py`, `pe_config.py` |
| How spins change with mass | `hier_fit.py` (first pass), `pdet_chi.py` and `sel_fit.py` (corrected for what detectors miss), `lvk_gtwou.py` (LVK's own fit) |
| Judge each rebel against its neighbours | `crowd_odds.py` |
| How many would noise fake? | `mirror_universe.py` |
| The half-heard signals: list, recordings, fakes, verdict | `faint/` |
| Our own search through four days of recordings | `search/` |
| Children of earlier mergers, and the bet for the next observing run | `family.py`, `bet.py` |
| Everything side by side | `scorecard.py`, `make_small.py`, `check.py` |
| Figures | `plot_census.py`, `plot_known.py`, `plot_faint.py`, `plot_search.py` |
| Turn the recordings into sound | `make_chirps.py`, `roll_call_mp3.py` |
| Build and check the Skydex package | `skydex/pack.py`, `skydex/images/` |

Each script explains its arguments at the top. The sample files are too large for git, so the scripts download them again. `requirements.txt` lists the versions we used.
