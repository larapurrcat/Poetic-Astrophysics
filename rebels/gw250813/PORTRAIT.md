# GW250813: portrait of a suspect (26 Dec 2026, section 4 updated 28 Dec)

Detected 13 Aug 2025, 02:12 UTC, by LIGO Hanford (SNR 17.4), LIGO Livingston (11.8) and Virgo (5.0);
network SNR 21.6. About 660 Mpc away (z = 0.14). Two black holes of **34 (31-39)** and **29 (23-32)**
solar masses merged into one of **60** solar masses. LVK's GWTC-6.0 flagged it, with GW250818, for its
negative effective spin and said the catalog "does not include a detailed study". This is ours.

## 1. The signal is clean
![qscan](figures/gw250813_qscan.png)
A textbook chirp in both LIGO detectors. Within 8 seconds of the merger nothing else comes close: the chirp
reaches a loudness of 10.5 in Hanford and 9.9 in Livingston, and the loudest other blips reach 5.0 and 5.4.
Every frequency band carries its share of the signal (band test 1.3, 1.2 and 1.2 in Hanford, Livingston and
Virgo, where pure noise gives about 1), and once the chirp is subtracted nothing unusual is left
(`../code/glitch_check.py`, results in `../results/checks/glitch_check.json`).

## 2. Which black hole spins backwards?
![compass](figures/gw250813_spin_compass.png)
- **The heavier one, most likely**: 84-92% chance its spin tilts more than 90 degrees from the orbit,
  depending on waveform model (random would be 50%).
- The lighter one leans backwards too (66-74%). Both backwards: 54-61% (random: 25%).
- How fast they spin is barely measured (each 0.4-0.5, range 0.05-0.9), and the wobble from sideways
  spin is not clearly heard (precession SNR 2, below the ~3 needed). The verdict comes from the
  **length and rhythm of the chirp**, not from wobble.
- Muting the lowest notes (20-30 Hz) in one or both LIGO detectors leaves it at 96-99% wrong-way.
- All five LVK analyses agree: odds of chi_eff < 0 between 64:1 and 199:1; chi_eff = -0.18 (-0.32 to -0.05).

## 3. What a wrong-way spin does to the song
![twin](figures/gw250813_twin.png)
Same two black holes, spins flipped. From the moment the wave passes 20 Hz to its peak, the wrong-way pair sings
**16.9** cycles in 0.57 seconds, its "obedient twin" **20.4** cycles in 0.66 seconds, and a pair without spin 18.6
(two independent waveform models agree). Spins along the orbit hold the pair apart a little longer
(the "orbital hang-up"); spins against it let them fall together sooner, and the merger sounds a little lower:
154 Hz at the peak against 169, then ringing at 225 Hz against 249. The final black hole spins at **0.63 (0.57-0.68)**, slower than the ~0.69 a
spin-free pair of these masses would make (98% probability): the backward spins act like a brake.

## 4. Do its neighbours make it less believable?
Its own data say 99% wrong-way. The next question is how common backwards pairs are among mergers like it, with a
heavier black hole of 20-45 suns, because a rare claim needs stronger evidence. The answer depends on the model:

| What we assume about the neighbours | Share of them clearly backwards (`chi_eff < -0.1`) | GW250813 is backwards | and clearly backwards |
|---|---|---|---|
| nothing (its own data) | | **99%** | 83% |
| LVK's ChiEffMixture model | 2% (0.5-7) | **90%** (84-94) | 21% (8-39) |
| LVK's GTwoU model | 12% (4-22) | **97%** (94-98) | 50% (28-67) |
| our strict model: ordinary pairs never go backwards | 1% (0.1-5) | **29%** (3-65) | 24% (3-54) |

That is why our scorecard leaves it open: probably backwards, but perhaps only just. It is either one of several quiet dissenters or a rare noise fluke. LVK's two models lean to the first, our strict
one to the second. More mergers in this mass range, or a deeper reanalysis of this one, can settle it.

## 5. Birth stories
| Story | Fits? | Why |
|---|---|---|
| Born together as a star pair, spins tipped by supernova kicks | Unlikely | Black holes this heavy form with little or no explosion kick, too weak to flip a spin past 90 degrees, and here probably **both** spins are tipped. |
| Met in a dense star cluster | Plausible | Partners found later have random spin directions, so backward spins are natural. How many such pairs hide in the 20-45 band is exactly what the models disagree about. |
| Second-generation: the 34-sun black hole is itself the child of an earlier merger | Possible, untestable here | Two ~17-sun black holes would merge into ~32 suns spinning at ~0.7. Spin magnitude is too poorly measured to confirm (data matches the prior). |
| Captured backwards in a gas disk around a supermassive black hole (AGN) | Possible | Retrograde orbits in disks can produce anti-aligned spins. A flash of light would support it. We have not searched for one. |
| Pushed by a third companion (triple system) | Possible | A distant third body can tilt the inner pair's orbit over time, leaving spins misaligned. |

## Files
`qscan.py`, `spin_compass.py`, `twin_compare.py` (+ `twin_compare.json`), figures in `figures/`.
Strain from GWOSC (shared folder `shared-gw-strain/`), samples from zenodo 24406113 (all 5 analyses).
