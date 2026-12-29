# The rules for the faint signals, written down before we listened

Same idea as in [RULES.md](RULES.md): first the rules, then the look. Changes go below the last line, with a date and a
reason.

**Written on 27 December 2026.** `chi_eff` is the effective spin: above zero, two black holes spin with their orbit; below
zero, against it. *Clearly backwards* means below -0.1.

## Who they are
LVK's search lists for 2024 and 2025 hold 82 signals that are more likely two black holes than noise (LVK's own estimate,
50% or more) and whose spins nobody at LVK has published. If LVK's estimates are right, about 57 of them are real mergers and
25 are noise. The list is `code/faint/signals.csv`, made by `code/faint/pick.py`.

One of them is no gamble at all. GW240406_062847 is a certain merger, loud in three searches. LVK gave no masses or spins
for it because the calibration notes of that engineering run were missing. We measure it like the others and say so.

## What we had already seen
- For all 82: time, loudness, and the masses and spins of the search's best template (a rough guess).
- For one published faint merger, GW240426_031451, a time test of our method: ours -0.05 (-0.34 to +0.14), LVK's -0.05 (-0.33 to
  +0.19).
- A faster method (`code/wave_wall.py`) on three known mergers. It failed on the heavy one, GW241225_082815, because it leaves
  out the wobble of the orbit. So we measure all of them the careful way.
- Williams and Williams, "Lurkers at the Threshold" ([arXiv 2611.16985](https://arxiv.org/abs/2611.16985)), measured 29 signals
  like these from an earlier season. One leans backwards (GW230823_142524: -0.41, 93% below zero). It is not in our list.

## How we measure
`code/measure.py`, the same as for the seven, on 1,024 seconds of raw recording around each signal (less if a detector was off)
and with 100 instead of 500 live points. That is a quick but complete measurement.

## Four checks
**1. Known answers.** 29 faint mergers with published spins (loudness below 10), measured the same way. In at least 26 of 29
our middle value has to land in the inner half of LVK's 90% range. If not, we find out why before we look at the 82.

**2. Hidden fakes.** 50 fake mergers with chi_eff from -0.6 to +0.4, with the weights and the loudness of our signals and hidden
in their recordings (`code/faint/plant.py`). The 90% range has to contain the truth in at least 40 of 50, each answer weighed
with the assumptions the fakes were drawn from. They also tell us how often an ordinary pair looks backwards to us, and
how many backwards ones we miss.

**3. Noise.** 40 signals from the same lists that are almost surely noise (LVK's estimate below 5%), each the closest match in
weight and loudness to one of ours. How many of them look like backwards mergers?

**4. The count.** From 2 and 3 we work out how many of the 82 would look backwards if not one of them were. We show that number
next to the number we find.

## Who is a suspect
The same cut that picked the seven: odds of more than 10 to 1 for below zero, and better than even for clearly backwards.
Every suspect gets the full treatment: 500 live points, the second recipe for the wobble, each detector alone, four bands of
notes muted one at a time, and the glitch check.

**Is it real at all?** LVK's estimate was made without looking at the spin, and noise likes to look strange. So for every
suspect we work it out again: LVK's odds, times the share of real mergers that would become suspects (check 2, with LVK's
crowd), divided by the share of noise signals that do (check 3; if none does, we count half a signal).

## The words we will use
- **New rebel candidate:** real with at least 90% after that correction, clearly backwards with at least 90% in the full
  measurement, and no detector and no band of notes turns it around (below 50%).
- **Lead:** still a suspect after the full measurement, and more likely real than not.
- Everything else: not enough to say.

We publish the whole table, whatever is in it.

## What else we do with them
**The bet.** LVK has two crowd models that disagree about backwards pairs between 20 and 45 suns. For every signal in that range
we ask which model expected it more, counting it as a merger only as much as LVK does. The result goes on the scoreboard, whichever
side it helps.

---
## Changes after this point

- **27 December 2026, 23:28 UTC. A better ruler, before any of the 82 was measured.** Our practice run on GW241110 showed that
  nautilus with few live points makes answers too narrow (see [RULES.md](RULES.md)). So everything here is measured with the new
  method, `code/rounds.py`: `--net 400 --most 15000` in place of 100 live points, `--net 1000` in place of 500. That goes for the
  29 known mergers, the 50 fakes, the 40 noise signals and the 82. Four of the known ones had already been measured the old
  way (all four landed in the inner half). They are measured again.
  The new method also says how uncertain its percentages are. If a signal sits so close to one of our lines (10 to 1, 50%, 90%) that
  this matters, we measure it for longer before we decide.
  Two gaps in the rules, filled before we saw any result: "LVK's crowd" means whichever of its two crowd models gives the
  lower chance. And if a group of fakes or noise signals holds no suspect at all, we count half a one.
- **28 December 2026, 00:51 UTC. One guest.** GW230823_142524 is a half-heard signal from 2023, so it is not on our list of 82 (O4b and O4c only).
  Williams and Williams measured it before us ([arXiv 2611.16985](https://arxiv.org/abs/2611.16985)): chi_eff -0.41 (-0.67 to +0.05), 93% below zero, and an 86% chance to be a real
  merger. By the cut that picked the seven, that makes it a suspect. We measure it with the same method and `--net 1000`, and report it apart from the 82.
- **28 December 2026, 02:26 UTC. Heavy pairs are described at 20 Hz.** Our program described the spins of heavy pairs at a moment when they have all but merged
  (the whole story is in [RULES.md](RULES.md), 02:26 UTC). From now on every pair above a chirp mass of 16 suns is described at 20 Hz, as LVK does. The 50 fakes are drawn
  again with that note before any of them is measured, and five of the 29 known mergers are measured again. None of the 82 had been measured.
- **28 December 2026, 04:04 UTC. Recordings that break off soon after a merger.** Of the first 19 known mergers, 18 landed where they should. One was far off: GW240507_041632, with
  chi_eff +0.33 (-0.08 to +0.70) where LVK says 0.00 (-0.25 to +0.19). The reason was a rule of our own. `recordings.py` left a detector out if it had less than 33 s
  of recording after the merger, and Livingston, the detector that heard this one best, went off 19.6 s after it. So we had measured without our best ear. A merger is
  over in less than a second, so 33 s was far too strict. **What changes:** 17 s are enough from now on, and 9 s with a shorter noise filter (`measure.py --filter 16`).
  **Whom it concerns:** GW240507_041632, which is measured again with all three detectors, and one of the 82, GW240908_174149 (Livingston went off 13.8 s after it), which
  had not been measured. In a third case, the known merger GW250319_062536, Hanford went off 1.5 s after the merger. That is too close for us: we measure it
  without Hanford and count it as it comes out. We went looking because an answer differed from LVK's, so whatever GW240507_041632 says now is what counts. The
  first answer stays on record in `results/checks/first_try_without_livingston.json`.
- **28 December 2026, 04:13 UTC. A detector that is restless.** The known merger GW250702_133200 could not be measured at all: our program stopped with an error. Hanford had a
  storm four seconds after the merger, 480 times louder than its usual noise. Our rule about bangs looks only two seconds around the merger, so Hanford stayed in, although its
  noise there was already 2.5 times the usual. **What changes:** a detector is also left out if its noise within two seconds of the merger is more than 1.25 times
  the usual. We chose that number after looking at the noise, not at any spin: everywhere else in our lists it is between 0.95 and 1.1 times the usual, except where the old
  rule already applies. So GW250702_133200 is measured with Livingston alone and counts as it comes out.
  Also new, speed only: overtones that are added up anyway are now computed together (the waves agree to 15 digits).
- **28 December 2026, 04:25 UTC. A better rule for noisy detectors, before any of the 82 is measured.** The rule from 04:13 looks at the noise of a detector as a whole, and that misses the most common
  trouble: a rumble in the lowest notes. When we wrote it, only a fifth of our recordings had been checked. Now all signals have been, band by band (20-30, 30-40, 40-60, 60-120 and 120-300 Hz, two
  seconds around the merger). Nearly all sit between 0.7 and 2.5 times the usual energy. A few stick out, the worst with 440 times.
  **The rule now:** a detector whose energy in some band is more than 3 times the usual starts above that band, or is left out if the trouble reaches above 60 Hz. The old rule about bangs
  stays. LVK does the same by hand when it raises a detector's lowest note.
  **Whom it concerns.** Of the 82: GW240407_214946 (Hanford from 40 Hz, Virgo out), GW240525_201644 (Hanford from 30 Hz), GW240619_212357 (Livingston from 40 Hz), GW241106_110932 (Virgo from 60 Hz),
  GW250810_091103 (Virgo out, and only Virgo had heard it), and two with a bang in Hanford (GW240625_073331, GW250805_134908). Of the known mergers only GW250702_133200: Hanford from 60 Hz instead of not at all.
  Four of the 40 noise signals. We looked at the noise only. No spin of the 82 or of the noise signals has been measured.
- **28 December 2026, 04:41 UTC. How the 50 fakes are scored.** Two repairs in the score, found on the first seven fakes. The list of loudnesses that the fakes copy stopped at 20, but one of our signals has 23, so one fake
  (the loud one) could not be scored at all. And the score now judges each sample over all distances (`code/fair.py`, see [RULES.md](RULES.md), 04:41 UTC). The fakes, the measurements and the rule (at least 40 of 50) stay the same.
- **28 December 2026, 05:08 UTC. One overtone of very heavy pairs.** We asked LAL, the program that computes the waves, for the overtones in four separate calls, which is what cogwheel does. While making that faster we
  compared the four calls with a single call for everything, which is how LVK does it. Up to about 140 suns (both holes together, as seen on Earth) the two agree to a millionth. Above that, the overtone with m = 1 came
  out wrong when we asked for it on its own. The wave as a whole was then off by about 1%, in single cases by up to 24%. From now on all overtones come out of one call, with `code/split_waves.c` listening in.
  Those are exactly LVK's waves, and they take half the time.
  **Whom it concerns:** the 12 known mergers above 140 suns and the four such fakes among the 18 measured so far. All 16 are measured again and count as they come out. The old answers stay on record in
  `results/checks/heavy_old_waves.json`. None of the 82 has been measured.
- **28 December 2026, 06:14 UTC. The 50 fakes: passed.** 43 of 50 (the rule was at least 40, and a perfect method gets 45 on average). One repair in the score: fake 43 has a single sample at +0.97, far outside the
  range the fakes come from, and there `code/fair.py` divided by zero. Samples outside that range now count zero, as they always should have. Without the repair it is 42 of 50, so the rule is met either way.
  Two of the seven misses are the first and the last fake, which sit at the very edge of the range and can never count.
  Of the 15 fakes below -0.3 only two became suspects, of the 20 at 0 or above none did. So a suspect among the 82 means something, and no suspect means little.
- **28 December 2026, 07:20 UTC. Two signals made our program stop with an error, both because of Virgo.** By now 48 of the 82 are measured. These two are not, so we have not seen their spins.
  *GW240407_061416:* Virgo's recording is full of bangs, one every 10 to 60 seconds and up to 60 times louder than usual. They spoil its noise curve: near the merger Virgo has only a fifth of the energy that the curve claims.
  **What changes:** a detector is also left out if even its loudest band near the merger has less than half the usual energy. In all other recordings, 276 detectors so far, the lowest value is 0.8, so this concerns only one more
  measurement: fake 11, which sits in the same recording. It was measured with Virgo (0.00, -0.26 to +0.28, truth -0.38) and is measured again without.
  *GW241106_110932:* by our rule from 04:25 Virgo starts at 60 Hz here, above a rumble. But this pair is so heavy (about 280 suns as seen on Earth) that it ends near 60 Hz. Virgo hears nothing of it, and the program divides by zero.
  So it is measured with Hanford and Livingston.
- **28 December 2026, 07:49 UTC. How heavy can a pair be?** GW250805_134908 also stopped with an error, after 69 of the 82 were measured. cogwheel chooses for each signal which chirp masses to try. Normally that range ends at
  2 to 5 times the search's guess. For two signals it found no end and went on to 14 times the guess: GW250805_134908 (up to 668 suns) and GW240625_073331 (up to 366 suns). Both have a bang in Hanford, so we listen without our
  better ear. Pairs that heavy barely make a sound that our detectors can hear, so nothing rules them out, and some make no sound at all, which is where the program stopped.
  **What changes:** the range ends at 5 times the search's guess. That touches none of the other 183 measurements so far. GW240625_073331 had been measured (-0.04, 59% backwards), and 84% of that answer sat
  among pairs too heavy to hear. It is measured again. Neither version makes it a suspect.
- **28 December 2026, 08:31 UTC. All 82 are measured: one suspect, one close call.** *GW240408_081753* is the suspect (-0.57, 100% backwards). *GW240411_074140* came close (87% backwards, 77% clearly) and got the longer run
  of a suspect: 83% and 65%, so it is none. For five more signals the answer rests on fewer than 100 independent samples: GW250727_220426, GW250805_134908, GW240917_130237, GW240923_000715 and
  GW240901_195332. They get a longer run too, whatever it says, and the table joins both runs. For the suspect, muting everything above 160 Hz left only three independent samples, which is no answer. That run is repeated,
  longer.
- **28 December 2026, 09:03 UTC. Our only suspect was measured with a broken shortcut.** While taking a closer look at GW240408_081753 we compared our quick likelihood with the slow, exact one. For this signal they were up
  to 15 apart (in ln likelihood), where a hundredth is normal. *The cause:* to save time, cogwheel compares every wave with one reference wave, whose spins point exactly along the orbit or exactly against it. If they point against
  it and are about as strong as the orbit, the recipe (XPHM) flips that one wave over at the note where the balance tips, as if we suddenly saw the pair from behind, and every comparison is wrong at that note
  (`code/reference_flip.py`). The error made a few heavy signals look more backwards than they are.
  **What changes:** the reference wave is now made with XHM, the same recipe for pairs that do not wobble. It does not flip (`SteadyReference` in `code/measure.py`). All other waves stay as they were.
  **Whom it concerns.** `code/shortcut_check.py` takes 24 samples from every finished run and works out the exact likelihood for each. The typical error is 0.004. GW241110, the other six, the 20 practice fakes and the 29 known mergers
  are all below 0.06. Twelve first measurements are above 0.1: five of the 82 (GW240408_081753, GW240411_074140, GW240625_073331, GW250105_134047, GW250810_024336), six of the 50 fakes (10, 12, 15, 16, 21, 43) and one noise
  signal (GW240627_111755). These twelve are measured again and count as they come out, and so does the score of the fakes. The second looks at GW240408 and GW240411 are thrown away. Who gets the full treatment is decided anew
  from the new first measurements. The old answers stay on record in `results/checks/flipped_reference.json`.
- **28 December 2026, 09:13 UTC. The noise signals get the same second chance.** Five of the 40 noise signals are measured so far. One of them, GW240629_074801, passes the cut (98% backwards, 98% clearly), but its answer
  rests on only three independent samples. **What changes:** the rule from 08:31 now holds for the noise signals too. Every one with fewer than 100 independent samples gets a longer run, whatever it says, and
  the table joins both runs. Noise is judged exactly like the 82, or the comparison would not be fair.
- **28 December 2026, 09:23 UTC. The repeats, first half.** The six fakes are measured again with the repaired reference (the error of the shortcut is now 0.015 or less). The score stays the same: 43 of 50, with the same seven misses,
  and the same three suspects among them. GW240408_081753 is measured again too, and it stays a suspect: -0.44 (-0.59 to -0.22), 99% backwards and 99% clearly, from 34 independent samples. So it gets the full treatment, and four
  more of the 82 are still running.
- **28 December 2026, 09:37 UTC. A second witness.** All five repeats are in. Of the four others none is a suspect (GW240411_074140 is now 69% backwards), so GW240408_081753 stands alone. The first two answers of its full treatment
  are in as well: Hanford alone says 99% backwards, Livingston alone 49%. That gave us an idea for one more test, so we thought of it *after* seeing those two numbers, and it cannot change the words we agreed on above.
  **The question:** does the second detector make the case for a merger stronger? Our program works out how much better a merger explains the recording than plain noise does (the evidence). We compare the evidence of all detectors
  together with that of the better LIGO detector alone. For GW241110 the others make the case two million times stronger. A bang in one detector should gain nothing.
  **What a real merger does, and what noise does:** we measure the six known faint mergers closest in weight to GW240408 (chirp mass, our own measurement, both LIGO detectors on) with each LIGO detector alone:
  GW250711_032725, GW240824_205609, GW240618_071627, GW241125_010116, GW240527_183429 and GW241229_155844. And once all 40 noise signals are measured, the six of them that are closest in weight, picked the same way.
- **28 December 2026, 09:59 UTC. The full treatment of GW240408_081753 is done.** By the words above it is not a new rebel candidate: the longer run has it 95% backwards and 87% clearly backwards (the rule asks for 90%), and
  Livingston alone turns it around (49%). Whether it may be called a lead depends on the noise signals, which are running now. *The second witness:* for the six known mergers all detectors together make a merger 13,000 to 270
  million times more likely than the better one alone. For GW240408 it is 0.3 times. Numbers: `results/checks/faint_suspects.json` and `results/checks/second_witness.json`.
- **28 December 2026, 10:16 UTC. Two witnesses means two.** In the numbers above, "all detectors" included Virgo for five of the six known mergers and for GW241110. Now both sides use Hanford and Livingston only, measured again
  without Virgo. The six known mergers gain factors of 19,000 to 300 million, GW241110 1.2 million, and GW240408 stays at 0.3 (Virgo was not on). These are the numbers we quote. GW241110 without Virgo comes out at -0.33
  (-0.51 to -0.10), 98.9% backwards, so Virgo does not carry that answer either.
- **28 December 2026, 13:00 UTC. Our net missed a part of some heavy signals. Everything in this file is measured again with a better one.** GW240411_074140, our close call, came out 69% backwards, from 180 independent samples. Each closer look gave
  less. So we looked at the single tries that count most, and found three weak spots in `code/rounds.py`.
  *Two stories.* A short, heavy chirp can be told in two ways that fit almost equally well: two similar holes that spin backwards, seen from above, or an unequal pair whose orbit wobbles, seen from the side. The first story is wide and easy to hit.
  The second is a narrow corner, and our net rarely landed there. So some heavy signals came out too backwards, and nothing in the output gave it away.
  *A bad hint.* Before each full comparison we make a quick sketch that suggests a chirp mass. For light pairs it is right to a hair. For heavy, faint ones it is hardly better than a guess, but it chose the masses we tried and the binaries we
  skipped. *A tight range.* cogwheel's range of chirp masses is made for loud signals. For about ten of our 172 recordings the answer ran into its edge.
  **What changes.** *Scouts:* before the net is thrown, a hundred binaries wander through all possibilities, first in a warm world where a bad fit hardly matters, then step by step in a colder one, until they sit in every corner that fits. They only
  teach the net where to look. What counts are throws of a frozen net, as before. *Masses* are chosen in three ways, and the net learns which one to trust. *The range* is wider at both ends. *A net that rests on a few lucky throws* (worth less than
  2% of its tries, or more than a tenth of the answer in a single one) makes way for a new one, at most twice. LVK's distances are in from the start instead of being added at the end. We built it on a puzzle with two such stories whose answer we
  know (`code/two_stories.py`). The final version finds both every time (35 of 35 tries). A draft whose scouts started in the cold world managed that in only 5 of 12.
  **What is measured again:** the 50 fakes, the 82 signals and the 40 noise signals, all with the same settings and new random numbers (`--net 200 --most 14000`). The new answers replace the old ones, whatever they say. The old ones stay on record
  in `results/faint/first_version/`. A signal with fewer than 100 independent samples still gets a longer run, as before.
  *The second witness* is measured again too. Its question compares two runs, so from now on the evidence always counts chirp masses from 5 to 200 suns, whatever range a run has tried.
  **Two exams come first.** The ten heaviest of the known mergers, where the old net was weakest: our middle value has to be in the inner half of LVK's range for at least 9 of them. And the 50 fakes: at least 40 inside our range, the old rule. If
  the new net fails one of them, we stop and say so.
  **What we know as we write this.** While we were building it we measured a few signals with drafts of the new net. GW240408_081753, the one suspect, is 76 to 80% backwards instead of 95 to 99%, so it will no longer pass our cut. GW240411_074140 is
  a coin flip (55 and 56% in two runs that agree). GW241110, our strongest, stays where it was: -0.33 (-0.51 to -0.08), 98% backwards. The known merger GW241125_010116 (+0.12 instead of +0.10) and fake 27 (+0.05 instead of +0.01, truth -0.04) did
  not move much. The noise signal GW240629_074801 is clearly backwards with both nets, though on few samples (98 and 99.9%), so pure noise can make a suspect. Nothing else has been measured with it.
- **28 December 2026, 14:00 UTC. The first exam is passed, and one bug fixed.** For all ten of the heaviest known mergers our middle value lies in the inner half of LVK's range (rule: at least 9). On average we are 0.013 above LVK, the typical
  difference is 0.06, and our range is 1.04 times as wide (`results/checks/faint_known_second_net.json`). Then the first of the 50 fakes stopped the program before its first throw. It is a very heavy pair (175 and 143 suns, as seen on Earth), and the wider
  mass range now reaches pairs so heavy that they are over before their notes get to 20 Hz. The program compared such a silent wave with the recording and divided zero by zero. Now silence counts as silence. This changes nothing for a
  signal where it did not happen, and where it happened there was no answer at all.
- **28 December 2026, 14:50 UTC. The fakes get the same second chance.** 31 of the 50 fakes are measured with the new net. For three of them (09, 14 and 20, all light pairs) the answer rests on fewer than 100 independent samples. A signal or a piece of
  noise like that gets a longer run (08:31 and 09:13 UTC), and a fake should be treated the same, or the exam would test something else. So every fake with fewer than 100 gets one too, and the table joins both runs. All three are inside our range as they
  stand, so this can cost us points but not win any.
- **28 December 2026, 16:05 UTC. Light pairs keep the first version of the net.** The new net was built for short, heavy signals. All 50 fakes are measured with it now, and it turns out to be the weaker tool for long, light ones. Ten fakes have a
  chirp mass below 20 suns. The first version made 3,134 independent samples out of 121,500 tries on them, the second 1,510 out of 118,600, and four of the ten answers rest on fewer than 100 (with the first version one does). *Why:* the good fits of a light
  signal pin the chirp mass to a hair but leave the spins wide open. The second version keeps close to good fits it has met, so it leaves gaps. We tried three repairs this afternoon. One helped GW230723 and none was good enough for the light fakes.
  *Do the two versions agree?* Yes. For the six light fakes where both can be trusted the middle value moves by 0.03 on average (0.09 at most, for fake 03, where the first version has only 64 samples). The weak spot of the first version, two stories
  that fit equally well, needs a short, heavy chirp.
  **What changes:** the border is a chirp mass of 20 suns, by the guess of the search (none of our signals sits between 19.7 and 20.2). Below it the answer of the first version stays: ten fakes, 13 of the 82 signals and seven noise signals. If it
  rests on fewer than 100 independent samples, a run of the second version joins it, a longer one if needed. Above it nothing changes. We made this choice by the number of independent samples, after we had seen the answers of both versions for the
  ten fakes. The exam scores 43 of 50 this way and 42 with the second version alone (fake 03 makes the
  difference). Two heavy fakes, 27 and 44, still get their longer runs.
  *Also:* the longer runs stop at 300 independent samples or 40,000 tries. Fake 41 stopped the program: one of its scouts met a pair so heavy that it is silent, and cogwheel refuses to compare silence. Such a scout now simply turns back
  (`forgiving` in `code/measure.py`). And the other 19 known mergers take the exam as well, the 16 heavy ones with the second version.
- **28 December 2026, 17:20 UTC. The heaviest pairs merged at the edge of our time window.** `code/shortcut_check.py` is the check that caught the reference wave this morning. It draws 24 samples of every run and compares them the slow, exact way. Of the first 53 runs with the
  second version two came out above 0.1: fakes 12 (0.25) and 00 (0.35, the heaviest of all 50). *The cause:* cogwheel listens for the merger in a window of 0.14 seconds around the moment its reference wave picks. A pair of 300 suns, as seen on Earth, makes only one or
  two swings that we can hear, so that moment can be far off. For fake 00 it is 66 milliseconds early, almost half the window. Then the best answers sit at the edge of the window or behind it, where the program cannot see them. For fake 00 the fit is up to 6 better (in ln likelihood) behind the edge.
  **What changes:** the window is twice as wide (`WINDOW` in `code/measure.py`). That costs no time, and for ordinary signals it changes nothing: for fakes 05 and 39 the likelihood stays the same to within its own noise. All runs that start from now on have it. The check now
  also compares the samples whose merger comes earliest and latest. A run is measured again if its error is above 0.1 (the old rule), or if three or more of those early and late ones are off by more than 0.1. So far that concerns the two fakes and two of the 82
  (GW240527_150907 and GW240701_013826). Every older run is being checked too, both versions of the seven and the 29 known mergers included. None of the seven is anywhere near an edge.
- **28 December 2026, 17:56 UTC. Exam 2 is passed.** The true spin lies inside our 90% range for 45 of the 50 fakes (rule: at least 40, and a perfect method gets 45 on average). Ten light ones come from the first version of the net, 40 heavy ones from the second.
  Fakes 00 and 12 were measured again with the wide window, and fakes 27 and 44 got the longer run that the rules give to anything with fewer than 100 independent samples. *What our cut does with them:* it picks two of the 15 fakes that spin
  strongly backwards (below -0.3), one of 15 between -0.3 and 0, and none of the 20 above. So the cut is hard to fool, but for signals this faint it misses most real rebels. Numbers: `results/checks/faint_fakes.json`.
  *The edge of the window, looked at again:* GW240527_150907 was 99.8% backwards through the narrow window, on eight independent samples. With the wide one it is 62%, on 240, and the check finds no error left (0.003). GW240701_013826 goes from 63 to 66%.
- **28 December 2026, 19:14 UTC. All 82 are measured. Signals without a moment.** None of the 82 passes the cut. Five rest on fewer than 100 independent samples and get a longer run, as the rules say: GW240525_201644, GW240630_115348, GW240901_195332, GW240923_000715 and GW250727_220426.
  Three have failed the check of the window's edge although they had the wide window: GW250805_134908, GW250810_091103 and GW251108_173726. *The cause for the first two:* our own measurement finds plain noise more likely than a merger (ln evidence -0.9 and -4.2). A signal that is
  hardly there has no clear moment, so its answers fill the whole window from edge to edge, however wide it is. **What changes:** a run that the check has marked goes through `code/window_edge.py` before anything is measured again. It drops every sample whose merger
  comes within 10 milliseconds of an edge, where the numbers go wrong. What is left is exact, for a slightly shorter window. If both percentages (backwards and clearly backwards) stay within 2 points, the answer stays. If not, the signal is measured again with a wider window.
  The noise signals get the same treatment. *The three:* 45.3% backwards with the edges and 44.4% without, 49.9% and 49.8%, 47.9% and 47.9%. So all three stay. For the third nothing sits near an edge at all: six of its earliest and latest samples are off by up to 0.24, and the typical error is 0.004.
- **28 December 2026, 23:43 UTC. Silent giants, once more.** One noise signal, GW250119_024451, broke down twice. The net also throws a few pairs of up to 1,200 suns, and at the notes we listen to those are silent. Before a full listen our program makes a quick sketch that tells it which chirp mass to try. For a silent pair
  the sketch divided zero by zero, and one such pair spoils the whole sum. It now keeps the chirp mass that the net had guessed (`code/rounds.py`). A run that meets such a pair could not finish before, so no older answer is affected. The signal is measured now: 51% backwards, on 556 independent samples.
- **29 December 2026, 00:23 UTC. What we leave out, so that we finish.** We decide this before we have seen any of the runs it is about.
  *The loud bangs.* Five of the noise signals pass our cut for a suspect: GW240627_111755, GW240629_074801, GW241229_165528, GW250620_200731 and GW250706_095529. All five are loud bangs, and our net never settles on them: each answer rests on one to eight independent samples. By the rules they should get a longer run. For the first two we
  have tried more than that (one net for each range of chirp mass, `code/corner.py`), and after 3,000 and 5,000 throws both still stood at three. So there is no longer run for these five. They count as noise that passes our cut, which is the harder reading for us. The two others with fewer than 100, GW240829_085900 and GW250225_035005, do get theirs.
  *The second witness.* It is measured again for GW241110, GW240408 and the six known mergers, as announced on 28 December. We leave out the other six suspects: all of them are on the list of mergers that LVK is sure enough about to study as a crowd. As a control the test also gets five pieces of noise that both LIGO detectors recorded: the three bangs among
  the five above for which that holds, and the two signals whose weight comes closest to GW240408's.
- **29 December 2026, 01:14 UTC (result). The noise.** All 40 pieces are measured. Five pass our cut, the five bangs named at 00:23 UTC, each on one to eight independent samples. Of the other 35 all but one rest on more than 100. The exception is a sixth bang, GW240911_075016, with 54, and it is 4% backwards. 17 of the 40 are more likely backwards than not.
  None of the 82 half-heard signals passes the same cut. If a quarter to a third of them are noise, as LVK's estimates say, and that noise were like our 40 pieces, we should have seen about three false suspects among them. So the noise in the list of 82 must be tamer than that: LVK's search programs have already thrown out most of the bangs.
  *Checks:* `shortcut_check.py` marked twelve of the noise runs. For nine of them `window_edge.py` finds that the edges change nothing (one point at most). Three light ones, GW240911_075016, GW241006_062753 and GW250815_032208, are off by 0.2 to 0.5 although nothing sits at an edge. *New:* `code/long_way.py` takes 400 samples of such a run, compares each of them with the
  recording at every single note, and weighs them again. The chances move by 1.3 points at most. The limit is 2 (19:14 UTC), so these answers stay.
  The same goes for four signals that `window_edge.py` had cleared but whose typical error is above 0.1 (GW240420_042034, GW240624_210640, GW250811_233900 and GW251016_125505, the last one of the 82): 1.1 points at most. Numbers: `results/checks/long_way.csv`
- **29 December 2026, 01:35 UTC (result). All 29 known mergers, now with the version of the net that counts.** The 26 heavy ones are measured with the second version, the three light ones (GW240526_093944, GW240627_131622 and GW240916_184352) with the first, just like the 82.
  All 29 middle values land in the inner half of LVK's range (rule: at least 26). Our spin lies 0.02 above LVK's on average, the typical difference is 0.05, and our ranges are 1.02 times as wide. Every answer rests on more than 160 independent samples, and `shortcut_check.py` finds
  no error above 0.01 for the 15 newest. Numbers: `results/checks/faint_known.json`. The first version of the net had passed the same exam, also with 29 of 29 (`results/faint/first_version/known.json`).
- **29 December 2026, 03:11 UTC (result). The second witness, with the second version of the net.** For the six known faint mergers the second LIGO detector makes the case 6,800 to 260 million times stronger, for GW241110 1.6 million times. For GW240408 it makes it weaker (0.7). The five pieces of noise were picked at 00:23 UTC, before any of these runs, and for all five it
  makes the case weaker: 0.001, 0.002 and 0.02 for the three bangs, 0.05 and 0.7 for the two that weigh about as much as GW240408. So the test does what it should: every real merger gains, no piece of noise does. For the three bangs the size is rough, because our net never settles on them (1 to 25 independent samples). *Checks:* `shortcut_check.py` marked three of these runs, two of GW250811_233900 and one of GW240627_111755. The long way round moves their evidence by less than 0.1
  (ln), too little to change a side. The answers of the first version (28 December, 10:16 UTC: 19,000 to 300 million, 1.2 million, 0.3) are in the history of `results/checks/second_witness.json`.
