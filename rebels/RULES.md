# The rules, written down before we looked

It is easy to fool yourself with data. You run a test, you don't love the answer, you change the test a little. So we
wrote these rules first and saved them here with a date. If we have to change one, the change goes at the bottom, with
the reason. Nothing above that line gets edited.

**Written on 27 December 2026.** `chi_eff` is the effective spin: how much two black holes spin with their orbit (above
zero) or against it (below zero). *Backwards* means below 0, *clearly backwards* means below -0.1.

## What we had already seen
- LVK's published measurements of all seven suspects, and every test in [FINDINGS.md](FINDINGS.md).
- Our own measurement of GW241110, almost finished: chi_eff -0.32 (-0.50 to -0.08), 98.9% backwards.
- Three of the twenty practice mergers.
- GW241110 on the fast yardstick (`code/wave_wall.py`): the best backwards wave beats the best ordinary wave by 4.0 in
  ln likelihood. Hanford alone says 94% backwards, Livingston alone 91%. No fake merger had been measured with it.
- The doubt we have to answer. Tenorio ([arXiv 2601.02467](https://arxiv.org/abs/2601.02467)) simulated catalogues of 150
  mergers and picked the most backwards one from each. In about 70% of them, that merger did not really spin backwards.
  Our own simulation says something similar: in a world without backwards pairs, the best case among 297 mergers would
  still look as strong as GW241110 about half the time.

## 1. The practice run
**Question:** can `measure.py` read back spins that we know?
**Test:** 20 fake mergers with chi_eff from -0.55 to +0.55, hidden in the recording that holds GW241110
(`code/practice.py`). For the score, each answer is weighed with the assumptions the fakes were drawn from.
**Rule:** the 90% range has to contain the truth in at least 16 of 20. (A perfect ruler manages that 96 times in 100.)
Otherwise our own measurement does not count, and we say so.

## 2. The luck test
**Question:** how often does an ordinary merger look as backwards as GW241110 by accident?
**Test:** 1,000 mergers with chi_eff of zero or more, one every four seconds in the same recording, as loud as GW241110
and chosen to be as hard as possible to tell from it (`code/luck_test.py`). The score is the edge: how much better the
best backwards wave fits than the best ordinary one.
**Rule:** we count the fakes whose edge is at least GW241110's. One in a hundred or fewer: the measurement itself is
unlikely to be luck. More than that: we stop calling GW241110 the strongest case.
**What it cannot do:** answer the doubt above. We searched 297 mergers, so rare luck gets 297 chances. We report that
number next to this one, whatever it is.

## 3. The oval orbit test
**Question:** could an ordinary pair on an oval orbit look like a backwards one? Both shorten the signal.
**Test:** waves for oval orbits (SEOBNRv5EHM), with an eccentricity from 0 to 0.3 when the main note passes 20 Hz, every
value equally likely, on the same yardstick.
**Rule:** the minus sign survives if at least 90% of the answer is still backwards. If an ordinary oval wave fits within 1
in ln likelihood of the best backwards one, we say that this recording cannot tell the two apart.

## 4. One detector, one band of notes at a time
**Test:** GW241110 again with Hanford alone, with Livingston alone, and with the notes from 20 to 40, 40 to 80, 80 to 160 and
above 160 Hz muted, one band at a time.
**Rule:** no single detector and no single band may turn the answer around, meaning below 50% backwards.

## 5. The other six
Measured with `measure.py` in exactly the same way, whatever the practice run says about the method. We keep our number even if we
like LVK's better.

## 6. The half-heard signals
82 signals from 2024 and 2025 that are more likely real than not (LVK's own estimate, 50% or more) but too faint for LVK
to publish their spins. Their list is in `code/faint/`. The rules for them are written in a separate file before the first
one is measured.

---
## Changes after this point

- **27 December 2026, 18:58 UTC. A new name, the same test.** The luck test is now called the *false alarm test*, and its
  script is `code/false_alarm_test.py`. "Luck" sounded as if we were counting on it. No fake had been measured yet, apart
  from the few that check the hiding itself: six fakes added to the raw recording before any cleaning score the same as
  when they are added after it (their edges differ by 0.02 at most).
- **27 December 2026, 23:28 UTC. The practice run caught a flaw in our ruler, so we built a second one.** The fakes were
  measured with quick settings (250 live points; GW241110 got 500 and stricter ones). With 15 of the 20 scored, the truth was
  inside our 90% range only 12 times, and every backwards fake came out too close to zero. The reason: nautilus walks towards
  the best fits, and with few live points it stops looking at the places where the fit is a little worse. On two fakes it had
  lost about two thirds of the answer.
  The second ruler is `code/rounds.py`. It does not walk. It casts a net: thousands of pairs drawn from LVK's starting
  assumptions, more of them where fits turn out good, then the plan is frozen and only the pairs drawn after that count. It also
  says how uncertain its own percentages are. On GW241110 the two rulers agree (98.5% and 98.8% backwards).
  **What changes:** `measure.py --net 1000` replaces nautilus in tests 1, 4 and 5, and GW241110 is measured once more with it.
  The second practice run uses the same 20 fakes and the same rule: 16 of 20, or our measurement does not count. We publish both
  scores. We built the second ruler while looking at four of these fakes (01, 02, 07 and 10), so we also give the score without
  them. The 50 fakes of [FAINT_RULES.md](FAINT_RULES.md), which neither ruler has met, are the fresh test.
  **What we noticed too late:** two of the 20 fakes (true chi_eff -0.56 and +0.55) sit at the very edge of what the fakes' own
  assumptions allow, where even a perfect ruler misses. A perfect ruler would get about 17 of 20 here and pass in 85 of 100
  tries. We keep the rule as it was.
- **27 December 2026, 23:57 UTC. Two repairs to the new ruler, before its first score.** Its quick pre-check judged strongly wobbling
  pairs too harshly (we saw that on fake 00), and a net that makes way for a better one now still counts. The three runs that had
  started were stopped unscored, and all 20 start again. That makes five fakes the new ruler was built on: 00, 01, 02, 07 and 10. The score
  without them will stand next to the full one.
- **28 December 2026, 00:03 UTC. The first practice run, for the record.** The truth was inside our 90% range for 16 of 19 fakes, so the
  first ruler passes the rule. (Fake 17 was still running. We stopped it, because it could not change the outcome.) We replace the
  ruler anyway: two of its three misses are the two most backwards fakes, and backwards is what we are after. All scores:
  `results/checks/practice_first_ruler.json`.
- **28 December, 00:36 UTC.** Two extra tests for GW241110, thought of after we knew its answer (`code/out_of_tune.py`): weigh our samples again with
  LVK's own noise curves, and with small random errors in the tuning of the detectors, as large as LVK says they may be. No pass or fail here.
  We report how far the answer moves.
- **28 December, 01:20 UTC.** A second look at the false alarm test, also an extra. The 1,000 ordinary mergers were measured with a fast yardstick,
  because the full measurement would take weeks. So we take the ten with the largest edges and measure them with the full method
  (`--net 1000`), as we did with GW241110. How many still look as backwards as GW241110 does? The official count stays 3 of 1,000.
- **28 December, 01:42 UTC. A bang next to fake 17.** The new method could not settle on this fake: after 30,000 tries its answer was worth 4 independent
  samples, and we ask for 1,000. We looked at the recording and found the reason. Virgo has a bang 0.74 seconds after the moment of the fake, 150 times
  louder than its usual noise. (The first method got stuck on the same fake.) From now on `measure.py` leaves out a detector that has something more than
  20 times louder than its usual noise within 2 seconds of the merger, and says so in the result. Fake 17 is measured again without Virgo. We wrote this down before we saw
  the new answer. The rule changes nothing for the other 19 fakes or for GW241110: the loudest thing next to them is 12 times the usual noise.
- **28 December, 02:06 UTC. The second practice run, for the record: 18 of 20.** The rule was 16. Without the five fakes that we built the method on it is
  15 of 15. The two misses are fake 00, the one at the very edge (true chi_eff -0.56, our range ends at -0.55), and fake 07. Of the four fakes that spin
  most backwards, the first method caught two and this one catches three. All scores: `results/checks/practice_second_ruler.json`. So our own measurements count.
- **28 December, 02:26 UTC. A fault in how we described heavy pairs.** GW241225, one of the other six, came out at +0.01 (-0.18 to +0.15), only 45% backwards. LVK says
  -0.17 to -0.23 and 89 to 96%. Looking for the reason, we found a fault of our own, and it shows without any recording. Spins wobble, so a program has to say at
  which moment it describes them. Ours (cogwheel) takes the average note of the signal, 75 Hz for this pair. But a pair this heavy has all but merged by then:
  LVK's recipe can follow it only up to about 64 Hz, and only up to 40 to 55 Hz if it spins backwards. Past that point it makes a slightly different wave (test
  waves agree to 99.4% instead of 99.99%), and it gives up on a quarter of random pairs, most of them forward spinners (`code/reference_note.py`).
  **What changes:** above a chirp mass of 16 suns (about 37 suns in total) `measure.py` now describes the spins at 20 Hz, the note that LVK uses. Our waves then
  match the ones LVK's program makes (60 random heavy pairs: 99.999% typical, 99.8% worst, none given up).
  **What is measured again:** GW250813, GW241225, GW241127, GW240920 and the five heavy ones of the known mergers that were done. The first answers stay on record
  in `results/checks/heavy_first_try.json`. **What stays:** GW241110, its 20 fakes, GW230723 and GW250818. They are light, and their note lies well inside the reach.
  Yes, we went looking because our answer differed from LVK's. So we fix the rule here before we see the new answer: whatever comes out for these four now is what we report.
- **28 December, 03:02 UTC. Two things we decided after seeing GW241225's new answer.** It came out at 71% backwards, where LVK's data say 91% with the same
  waveform. We keep our number (rule 5). (1) The test with LVK's noise curves was planned for GW241110 only. We now do it for all seven, to see where such a gap can
  come from. It is a diagnosis: it changes no answer. (2) Our own measurement now counts in the grades, like every other test, and it can only lower a grade.
  GW241225 goes from leaning to open because of it. When we wrote this, GW241127 and GW240920 were still running.
  And a fault in `code/out_of_tune.py`, found the same night: it compared LVK's curves with a fresh, slightly noisy copy of our own fits instead of the fits the
  answer was made with. For one event (GW230723) a single wave then outweighed all the others. All these tests are run again with the corrected script.
- **28 December, 03:33 UTC. Speed, nothing else.** A third of our computing time went into reading one table (it adds up all distances). `code/quick_table.py` reads
  the same table five times faster. On real recordings its sums differ by less than 0.0000001 (ln likelihood). We measured one of the known mergers both ways: 50.2% and
  51.6% backwards, give or take 2.4. Used for every measurement that starts after this note. All seven were measured before it.
  **Two more runs for GW241127.** Its orbit wobbles so much that 40,000 tries are worth only 109 independent samples, and we aim for 1,000. We add two runs with other
  random numbers and join the three (`code/pool.py`). The first run said 99.6% backwards, 87% clearly.
- **28 December, 03:50 UTC. For the record.** The three runs of GW241127 agree (99.6, 98.4 and 99.6% backwards) and together are worth 438 independent samples: chi_eff -0.19
  (-0.35 to -0.07), 99.3% backwards, 89% clearly. The noise-curve test is done for all seven (`results/checks/noise_curves.json`). With LVK's noise curves our program comes within
  0.03 of LVK's middle value for every one of them, also for the two where we differ with our own.
- **28 December, 04:15 UTC. We did not assume the same distances as LVK.** 23 of the first 26 mergers with a published answer (the test in [FAINT_RULES.md](FAINT_RULES.md)) came out a little
  further forwards than LVK has them, by 0.045 on average. That is small, but it is too regular to be luck. The reason: we say that we start from the same assumptions as LVK, and for
  the distance that was not true. Our program (cogwheel) takes a universe that stands still, where mergers simply grow in number with the volume. LVK lets the universe expand, which
  makes far mergers rarer. We checked that in LVK's own settings files. It matters because the same loudness can come from a lighter pair nearby or a heavier one far away, and
  on paper heavier goes along with more forward spin. Weighed with LVK's assumption, the 26 differ by 0.017 on average.
  **What changes:** every answer of `measure.py` is weighed with LVK's distances from now on, and so are the answers we already have (`code/distances.py`). This is arithmetic on
  the samples, nothing is measured again, and the old weights stay in the files. The score of our practice runs does not change, because it always used the assumptions the fakes were drawn from.
  **What we know as we write this:** the effect on the 26, nothing else. We have not looked at the seven. The far ones can only come out a little more backwards, which is the direction we
  would like, so we will show both numbers for every one of them.
- **28 December, 04:41 UTC. A sharper score for the hidden fakes.** To score a fake we weigh our samples with the assumptions the fakes were drawn from (`code/fair.py`). For loudness we did that in a wasteful way:
  each sample was judged only by the one distance it happened to be drawn with. For some fakes a handful of samples then decided everything. We noticed it on the first fakes of the faint set, where one
  answer had shrunk to a single sample. Now each sample is judged over all distances, which is a sum we can simply do. The average answer is the same, the noise is much smaller.
  **What it changes here:** our second method still has 18 of 20, with the same two misses. Our first method drops from 16 of 19 to **15 of 19**: it misses the three fakes that spin most backwards.
  So with a better score it would not even have passed. We had replaced it already.
- **28 December, 05:08 UTC. One overtone of very heavy pairs.** Above about 140 suns our program got one overtone slightly wrong (the story is in [FAINT_RULES.md](FAINT_RULES.md), 05:08 UTC). None of our seven is
  that heavy: the heaviest, GW241225, has 132 suns as seen on Earth. We checked 40 samples of each of the seven. Their waves differ from LVK's by about a millionth, so nothing here is measured again. Neither are the
  practice runs, which have GW241110's 28 suns.
- **28 December 2026, 09:03 UTC. A shortcut that breaks for some heavy pairs.** For a few of the half-heard signals our quick likelihood was wrong, because the reference wave that everything is compared with flipped over
  halfway (the full story is in [FAINT_RULES.md](FAINT_RULES.md), same date). We checked every run in this file against the exact likelihood: GW241110, the other six, the runs with one detector and the 20 practice fakes are off by
  0.05 at most, which changes nothing. From now on the reference is made in a way that cannot flip.
- **28 December 2026, 13:00 UTC. A better net, and a second measurement of the seven.** `code/rounds.py` has a second version, because the first one could miss a part of the answer for heavy, faint signals (the full story is in
  [FAINT_RULES.md](FAINT_RULES.md), same time). Our seven are louder and most of them are lighter, so we don't expect much to change. We check it anyway: all seven are measured once more with the new version and new random numbers
  (`--net 1000 --most 40000`). The two answers share nothing but the recording.
  *The rule:* if the middle value moves by no more than 0.03 and "clearly backwards" by no more than 5 percentage points, the first answer stays, because its method is the one that passed the practice run. If either moves further, the
  second answer counts, and the grade follows it. We show both in any case.
  *What we know as we write this:* GW241110, tried while we were building the new version, comes out at -0.33 (-0.51 to -0.08), 98.4% backwards and 93.1% clearly. The first answer was -0.32 (-0.51 to -0.07), 98.9% and 93.0%.
  None of the other six has been measured with it.
- **28 December 2026, 14:36 UTC. The second witness for all seven.** The test was made for the half-heard signals ([FAINT_RULES.md](FAINT_RULES.md), 09:37 UTC): when a real merger passes, listening to Hanford and Livingston together should make a
  merger more likely than listening to the better one alone. So far only GW241110 has taken it. Now the other six do too, three runs each (both, Hanford alone, Livingston alone) with the second version of the net (`--net 200 --most 14000`).
  *The rule:* if for one of them the second detector makes the case weaker (a factor below 1), we cannot call that one leaning any more. It becomes open. We expect all six to pass, because LVK's searches heard each of them in both detectors.
- **28 December 2026, 16:05 UTC. The second look at light pairs needs more tries.** For signals with a chirp mass below 20 suns the second version of the net agrees with the first but gets fewer independent samples out of the same work
  ([FAINT_RULES.md](FAINT_RULES.md), same time). GW240920, GW230723 and GW250818 are such light pairs. Their second look now runs until it has 300 independent samples or has used up 60,000 tries. The rule of 13:00 UTC stays: the first answer counts
  unless the second one moves too far. *What we know as we write this:* a draft of a repair, tried on GW230723, came out 94.6% backwards from 254 independent samples (first answer: 93.6%).
- **28 December 2026, 19:55 UTC. A third look at GW230723, and the same for GW240920 if it needs one.** The second look at GW230723 came out at 70.1% backwards, against 93.6% in the first. But it used up its 60,000 tries and is worth
  only 108 independent samples, and it moved from 89% to 70% while it ran, whenever one more heavy sample came in. Those samples are one family: pairs that wobble strongly, seen from the side, with a spin forwards of about +0.3. They fit the
  recording better than anything the first look found, and the exact likelihood confirms their fits. The first look has only a handful of them. LVK's own samples have almost none. So neither of our two answers can be trusted yet to say how much this family counts.
  *The third look:* the same program and the same recording, but the explorers are replaced by what the first two looks have found, with the rare finds made louder, so that the net learns this family from the start. A net may be
  replaced up to seven times. Learning never counts. Only throws of a finished net do. It runs until it has 400 independent samples or has used up 60,000 tries.
  *The rule:* the third look and the second are joined, each with the weight of its tries. If together they have at least 300 independent samples, they take the place of the second look in the rule of 13:00 UTC: the first answer stays unless the middle moves by
  more than 0.03 or "clearly backwards" by more than 5 percentage points, and otherwise the new answer counts and the grade follows it. GW240920 gets the same treatment if its second look ends with fewer than 300 independent samples.
  *What we know as we write this:* the third look at GW230723 is running. Its first net rested on a few lucky throws and was thrown away. The second one stands between 83 and 92% backwards after 5,000 tries and 95 independent samples. GW240920's second look is not finished either:
  81% below zero with 168 independent samples (first look: 89.5%). GW241110, GW241127, GW250813, GW241225 and GW250818 are settled, their first answers stay.
- **28 December 2026, 20:10 UTC. One net cannot hold two places. The third look, second try, and a referee.** We stopped the third look at GW230723 at its fourth net. Each net rested on a few lucky throws: after 2,000 to 5,000 tries they were worth 7, 95, 22 and 9
  independent samples, with 60, 83, 91 and 66% backwards. A net that has to cover the main answer and a small far corner does neither well.
  *The corner is real.* LVK also measured GW230723 with a second kind of waves (SEOBNRv5PHM). 95 of those 16,363 samples sit on a small island of their own: chirp mass 16 to 16.6 suns as heard on Earth, chi_eff around +0.28, seen from the side, and among the best fits of all. In LVK's
  samples with our kind of waves (IMRPhenomXPHM) there are only about ten near that place. So the question is only how much the island weighs.
  *Second try:* we cut the question in two. One net looks only at chirp masses above 15.95 suns (the gap next to the island), another one only below. Both count as if every chirp mass from 5 to 200 suns had been possible, so their evidences simply add up, and the share of the island follows from them.
  *The referee:* nautilus, the outside program of our first method, now without hurry: 1,500 live points instead of 250, and only what it finds after its learning counts (`--live 1500 --strict`). It measures GW230723 and GW240920.
  *The rule:* if each of the two nets reaches 200 independent samples, the two together take the place of the second look at GW230723 in the rule of 13:00 UTC. The referee is shown next to them. If it differs from them by more than 5 percentage points in "clearly backwards", we say so and grade GW230723 by the lower number.
  *GW240920:* its second look has ended with 83.1% backwards and 58.8% clearly (first look: 89.5% and 64.6%), from 242 independent samples. That is a bit too far from the first look, and too few samples. The whole difference is one single lucky throw: a very unequal pair (one hole six times as heavy as the other)
  with chi_eff +0.40, which carries 5.9% of the answer. Here the referee decides. If it has at least 1,000 independent samples, it takes the place of the second look.
  *What we know as we write this:* everything above. Neither the two nets nor the referee have given a number yet.
