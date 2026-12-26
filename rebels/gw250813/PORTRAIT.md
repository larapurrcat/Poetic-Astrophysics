# GW250813: portrait of the lone rebel (26 Dec 2026)

Detected 13 Aug 2025, 02:12 UTC, by LIGO Hanford (SNR 17.4), LIGO Livingston (11.8) and Virgo (5.0);
network SNR 21.6. About 660 Mpc away (z = 0.14). Two black holes of **34 (31-39)** and **29 (23-32)**
solar masses merged into one of **60** solar masses. LVK's GWTC-6.0 flagged it, with GW250818, for its
negative effective spin and said the catalog "does not include a detailed study". This is ours.

## 1. The signal is clean
![qscan](figures/gw250813_qscan.png)
A textbook chirp in both LIGO detectors. In a +/-8 s scan nothing else comes close in loudness (signal
peak energy 92 in H1 and 72 in L1; the loudest other blip is 20). No glitch is sitting on it.

## 2. Which black hole spins backwards?
![compass](figures/gw250813_spin_compass.png)
- **The heavier one, most likely**: 84-92% chance its spin tilts more than 90 degrees from the orbit,
  depending on waveform model (random would be 50%).
- The lighter one leans backwards too (66-74%). Both backwards: 54-61% (random: 25%).
- How fast they spin is barely measured (each 0.4-0.5, range 0.05-0.9), and the wobble from sideways
  spin is not clearly heard (precession SNR 2, below the ~3 needed). The verdict comes from the
  **length and rhythm of the chirp**, not from wobble.
- All five LVK analyses agree: odds of chi_eff < 0 between 64:1 and 199:1; chi_eff = -0.18 (-0.32 to -0.05).

## 3. What a wrong-way spin does to the song
![twin](figures/gw250813_twin.png)
Same two black holes, spins flipped (IMRPhenomXAS, from 20 Hz): the wrong-way pair sings **34.6** cycles
before merging, its "obedient twin" **36.6**. Spins along the orbit hold the pair apart a little longer
(the "orbital hang-up"); spins against it let them fall together sooner, and the merger rings at a
slightly lower pitch. The final black hole spins at **0.63 (0.57-0.68)**, slower than the ~0.69 a
spin-free pair of these masses would make (98% probability): the backward spins act like a brake.

## 4. How rare is it in its neighbourhood?
From our selection-corrected population fit (see ../FINDINGS.md): among mergers whose heavier black
hole is 20-45 solar masses, only **~1% (0.1-4%)** spin as backwards as chi_eff < -0.1. Among the 149 such
mergers we would expect ~1.6 (0.1-6.5) like it, so one is surprising but allowed.

This creates a real tension, its own voice against the crowd's:
- **Its own data alone:** 99% wrong-way.
- **Judged through what its neighbours do:** wrong-way probability drops to ~28% (3-65%), because the
  population says almost no one in this mass range spins backwards.
- **If the same signal came from the 12-20 or >45 neighbourhoods**, where messy spins are common,
  it would stay ~90% wrong-way.

So either GW250813 is a genuine dissenter in an obedient district (and the 20-45 band is less uniform
than it looks), or it is the rare noise fluke the crowd expects about once in this many events.
Only more events, or a deeper reanalysis of this one, can settle it.

## 5. Birth stories
| Story | Fits? | Why |
|---|---|---|
| Born together as a star pair, spins tipped by supernova kicks | Unlikely | Black holes this heavy form with little or no explosion kick, too weak to flip a spin past 90 degrees, and here probably **both** spins are tipped. |
| Met in a dense star cluster | Plausible | Partners found later have random spin directions, so backward spins are natural. But clusters should make the 20-45 band messier than we see, which is part of the puzzle. |
| Second-generation: the 34-sun black hole is itself the child of an earlier merger | Possible, untestable here | Two ~17-sun black holes (the 12-20 "rebel district"!) would merge into ~32 suns spinning at ~0.7. Spin magnitude is too poorly measured to confirm (data matches the prior). |
| Captured backwards in a gas disk around a supermassive black hole (AGN) | Possible | Retrograde orbits in disks can produce anti-aligned spins. No electromagnetic counterpart is reported to test this. |
| Pushed by a third companion (triple system) | Possible | A distant third body can tilt the inner pair's orbit over time, leaving spins misaligned. |

## Files
`qscan.py`, `spin_compass.py`, `twin_compare.py` (+ `twin_compare.json`), figures in `figures/`.
Strain from GWOSC (shared folder `shared-gw-strain/`), samples from zenodo 24406113 (all 5 analyses).
