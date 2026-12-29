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
- **28 December 2026, 20:43 UTC. The island is real, and the referee changes.** We asked LVK's own software (bilby, with LVK's settings and noise curve) to judge the 14 binaries that carry most of our second look at GW230723. It confirms every fit: island or not, its numbers are 4 to 7 below ours, and that
  gap is as wide for the backwards pairs as for the forward ones (it comes from the different noise curve). So nothing is wrong with the fits. We also judged LVK's samples with our own program. The 15 samples of LVK's IMRPhenomXPHM run above 15.95 suns are only the foothills of the main answer, with poor fits (22 to 29, where
  their other samples have 30 to 34). LVK's SEOBNRv5PHM samples on the island reach 38 with our kind of waves, better than all others. So with our kind of waves LVK's search never landed on the island. With the other kind it did.
  *The two nets of 20:10 UTC* are still running and still suffer from lucky throws (the best net so far is worth 120 samples). *Nautilus* turned out too slow: after 35 minutes it had learned 8 of perhaps 30 steps. We stopped it.
  *The new referee* is a net made of bell curves. It learns where to look from LVK's own samples: 32 bells for the main answer, 2 for the island, a broad one in case both missed something, and 6 more from a first lesson of 3,000 throws. Then it is frozen, and only throws made after that count. It shares our likelihood with
  `rounds.py`, but not the way of throwing or counting. It learns where to look from LVK, but how much each throw weighs comes only from the raw recording and our own noise curve.
  *The rule:* if the bells reach 300 independent samples and no single throw carries more than 5% of the answer, they take the place of the second look, for GW230723 and for GW240920, in the rule of 13:00 UTC (the first answer stays unless the middle moves by more than 0.03 or "clearly backwards" by more than 5 points).
  The two nets are then shown next to them as a check.
  *What we know as we write this:* the bells have just started on GW230723 and have not given a number. The two nets put the island's share between 7% and 19% so far, and what lies below 15.95 suns at 81 to 95% backwards.
- **28 December 2026, 21:04 UTC. The island has a history, and we got part of it wrong.** At 20:43 UTC we wrote that LVK's search never landed on the island with our kind of waves. That holds for the samples LVK offers today (the release of May 2026 and the later ones: 15 of 16,321 samples above
  15.95 suns, all of them foothills). It does not hold for their first release of August 2025 (Zenodo [17014085](https://zenodo.org/records/17014085)). There, 456 of 15,000 samples (3.0%) sit on the island, with chi_eff 0.24 to 0.42, and among them are the best fits of the whole run (61.2, the others reach 58.2).
  And we are not the first to see it. Xu and others ([arXiv 2512.19513](https://arxiv.org/abs/2512.19513)) describe small second peaks in GW230723's chirp mass in that first release, and they show that the heavy one shrinks with two newer kinds of waves. So we cite them for the island. What we add is its weight in our own measurement.
  *What we know as we write this:* the bells on GW230723 stand at 78% backwards and 61% clearly, from 13,000 throws worth 287 independent samples, with 8% on the island. For GW240920 they stand at 88% and 58%, from 11,000 throws worth 477, and no throw carries more than 1.4%. Both go on until they are worth 1,000 or have used 30,000 throws,
  and what they say then is what counts.
- **28 December 2026, 21:47 UTC. Result: GW230723 goes from 94% to 75%, GW240920 stays.** Both runs with the bells ended after the rule of 20:43 UTC was on file.
  *GW230723:* 30,000 throws, 464 independent samples, the heaviest single throw carries 2.9%. The rule is met. chi_eff -0.13 (-0.33 to +0.33), **75.5% backwards and 58.7% clearly**. The first look said -0.17, 93.6% and 74.2%. The middle moved by 0.036 and "clearly" by 15.6 points, so the new answer counts.
  The grade stays "leaning": its worst case is now 58.7%, our own measurement.
  *The two nets next to it:* below 15.95 suns 80% backwards (118 independent samples, too few for the rule of 20:10 UTC), above it 220 samples, all of them forwards. Together 71 ± 5% backwards and 54 ± 4% clearly. The island weighs 11 ± 1% there and 9 ± 3% with the bells. The evidences agree within 0.02.
  *GW240920:* 22,000 throws, 1,007 independent samples, the heaviest throw carries less than 1.4%. -0.13 (-0.28 to 0.06), 87.9% backwards and 60.9% clearly. The first look said -0.14, 89.5% and 64.6%. The middle moved by 0.008 and "clearly" by 3.7 points, so the first answer stays.
  *More than an island:* the island is only the clearest case. All over the main answer there are more pairs of the same kind: seen from the side and wobbling hard. In our first look they held 7% of the answer below 15.95 suns, in LVK's samples 7 to 8%, with the bells 20 ± 1.5%, and more than half of those spin forwards.
  Our first look had met this kind of pair, but none of its good fits, and what it had was worth 8 samples.
  *Are our fits right?* This decides everything, so we wrote the calculation behind each fit once more from scratch, by brute force (`code/darts.py`: a million random darts for each pair of holes). For 24 pairs, eight of each kind, it differs from cogwheel by 0.00, -0.03 and +0.08 on average (ln likelihood, scatter 0.05 to 0.13). So yes.
  *One more trap on the way:* cogwheel's own sum is a throw of dice, and for pairs seen from the side it sometimes misses its peak. A program that has just started misses it in three of four tries, one that is warm in 1 to 3 of 100. That hides good pairs, it never invents them.
  *What we can't settle:* LVK's samples hold fewer such pairs than we find, and their two releases differ from each other by a factor of 30 on the island. We think a rare corner is hard to find for their program too, but that is a guess. We will say so, and ask outsiders to look.
  *For the other results:* the first version of our net can miss pairs seen from the side when the chirp is light. Their chi_eff is mostly close to zero, so a signal that leans backwards then looks more backwards than it is, not less. So "none of the 82 passes the cut" stands. For the other six rebels we looked for a second story in LVK's samples and found none (`code/lvk_samples.py`, `results/checks/hills.json`).
- **28 December 2026, 22:03 UTC. The darts judge all seven answers.** The check from scratch (`code/darts.py`) started with 24 pairs of GW230723. We then gave it 15 pairs of GW241110, and there it found something: for seven rare pairs seen from the side it gets a fit that is better by 0.48 on average (ln likelihood),
  for eight usual ones by 0.08. So for this signal cogwheel's quick sum misses a part. We made sure that it is not our darts: for twelve random darts (one place in the sky, one distance, one moment each) our loudness and overlap are equal to cogwheel's own exact calculation in every digit, in all three detectors.
  *What we do:* the darts now judge the whole answer of each of the seven: up to 50 pairs from each part of it (clearly backwards, a little backwards, forwards), a million darts for each pair, and every part counts by the darts' fits.
  *The rule:* our answers stay the ones from `measure.py` and `bells.py`. If the darts move "clearly backwards" by more than 5 percentage points, we show both numbers next to each other, and the grade goes by the lower one.
  *What we know as we write this:* GW241110 is done: 98.8% backwards and 92.4% clearly with the darts' fits, 98.9% and 93.0% without. For GW230723 the first 80 pairs show no trend. The other five have not started or have given nothing yet.
- **28 December 2026, 22:19 UTC. It was our darts after all.** At 22:03 UTC we wrote that cogwheel's sum misses a part for GW241110. That is wrong. We looked for the missing part, and it sat in one place: at the very edge of what the speed of light allows. GW241110 reached Livingston and Hanford 10.0 ms apart, almost
  the longest delay there can be, so it came in along the line that joins the two detectors. Our darts knew only whole steps of 0.12 ms. The last step at the edge is half outside of what is possible, and we counted it in full. Without Virgo the mistake hardly showed. With Virgo it did.
  A dart can now land anywhere within a step, and the steps are eight times finer (`code/darts.py`). On the three side-view pairs that had been off by 0.63 to 0.77 the difference is now 0.02 to 0.28, about as much as a million darts can tell, and on two usual ones it is 0.00 and 0.04. We throw away the darts' answers so far, for GW230723 too, and start again for all seven. The rule of 22:03 UTC stays.
- **29 December 2026, 00:09 UTC (result). The darts agree with cogwheel for all seven.** We took 94 to 139 pairs from each answer, threw a million darts for each pair and let it count by the darts' fit instead of cogwheel's. Backwards / clearly backwards, in %, our run first and then the darts:
  GW241110 98.9 / 93.0 and 98.9 / 92.7, GW241225 76.8 / 48.3 and 78.4 / 50.3, GW230723 75.5 / 58.7 and 76.1 / 59.0, GW241127 99.4 / 89.2 and 99.7 / 91.4, GW250818 95.8 / 77.4 and 95.8 / 77.4, GW250813 99.0 / 84.3 and 99.0 / 85.3, GW240920 89.5 / 64.6 and 89.5 / 64.4.
  The largest step for "clearly backwards" is 2.3 points, so by the rule of 22:03 UTC our answers and all grades stay. The closest call is GW241225: a hair below even in our run, a hair above it with the darts. The rule says our run counts, so it stays open. The second story of GW230723 is no slip in the sum: for those pairs the two sums differ by 0.01 on average (ln likelihood), on the island by 0.06.
  *Another slip in the darts:* the table for their sum over distance ended at a loudness of 20. GW241127 is louder than that, so every one of its fits came out about 0.4 too high. The table now reaches 60, and GW241127 and GW250813 went through once more. A constant like that changes no chance (91.5% before, 91.4% after). *Where this check is weak:* for these two, the loudest of the seven, only about ten of a million darts land close enough to count.
- **29 December 2026, 01:14 UTC (result). The ten worst false alarms, measured the slow way.** This is the second look we announced on 28 December, 01:20 UTC, with `--net 300` instead of 1000 to save time. GW241110 is 98.9% backwards and 93.0% clearly backwards with the full method. Of the ten ordinary mergers that had fooled the yardstick most, one is at least as
  backwards (99.2%), another one at least as clearly backwards (93.2%), and none is both. The yardstick had counted two and one for the same two questions among all 1,000. The worst one on its list sits on a bang in Hanford. The full method leaves Hanford out there and gets 32%. Two of the ten answers are thin (73 and 28 independent samples).
  The official count stays 3 of 1,000. Numbers: `results/checks/false_alarm_second_look.csv`
- **29 December 2026, 01:41 UTC. GW230723 once more, the same bells with other dice.** `code/tail_check.py` gives our answer for GW230723 a k of 0.75. Above 0.7 it says that a run leans on lucky throws and should be longer. The log of the run shows the same: after 29,000 of its 30,000 throws it stood at 77.7% backwards and 60.5% clearly, then
  one single throw on the island took it to 75.5 and 58.7. So `code/bells.py` runs a second time with the same map and the same settings (another 30,000 throws) but other dice (`--seed 2912`).
  *The rule:* the two runs are joined throw by throw, so each counts by its throws and its evidence. The answer on file (75.5% and 58.7%) stays unless the joined one moves the middle by more than 0.03 or "clearly backwards" by more than 5 points. If the two runs differ from each other by more than 10 points, we say so wherever we quote the number.
  *What we know as we write this:* the second run has not started.
- **29 December 2026, 01:45 UTC. The second witness for the other six, after all.** At 00:23 UTC we had dropped this test to be done sooner ([FAINT_RULES.md](FAINT_RULES.md)). Our computer got through its list faster than we thought, and a test that we announced should be run. The rule of 28 December, 14:36 UTC stands: if the second detector makes the
  case for one of them weaker (a factor below 1), we don't call it leaning any more. None of the 18 runs has started.
- **29 December 2026, 02:05 UTC. The second run found the weak spot: the island needs a measurement of its own.** The second run has ended with 61.8% backwards and 45.3% clearly, where the first said 75.5 and 58.7. But it is worth only 25 independent samples, because one single throw carries 20% of it. Joined, the two say 68.2 and 51.6, worth 84, and that throw still carries
  10.5%. We ask for 300 independent samples and no throw above 5% (28 December, 20:43 UTC), so the joined answer does not count, and by our own yardstick the number on file rests on luck as well. *Where they agree and where not:* below 15.95 suns, where nine tenths of the answer sit, the two runs say the same: 83.3 and 83.6% backwards, 64.8 and 61.3% clearly, together worth 1,428
  independent samples with no throw above 1.3%. Everything they disagree on is the weight of the island: 9% in the first run, 26% in the second. Those two numbers rest on seven and two independent samples. We had given the island two bells, shaped by 107 of LVK's samples, and they do not cover it.
  *What we do:* the same bells throw only above 15.95 suns (`code/bells.py --only`). Their map is what our own three runs have found there (`code/corner.py map`: 2,397 finds), and the bells are wider. Then `corner.py join` puts the answer together: the part below from the two runs, the island from the new one, each with the weight of its evidence.
  *The rule:* the island run has to be worth 300 independent samples, with no throw above 5%. The answer from the two parts replaces the one on file if it moves the middle by more than 0.03 or "clearly backwards" by more than 5 points. If it does not, the number on file stays, and we say what it rests on. The island as our earlier net for it saw it (28 December, 21:47 UTC,
  220 independent samples, ln evidence 18.71) is shown next to it as a check.
  *What we know as we write this:* everything above. With the earlier net's island the two parts would give about 11% for the island and 74% backwards. The new run has not started.
- **29 December 2026, 02:25 UTC. A better map for the island.** The bells of 02:05 UTC did not work. After 2,000 throws they were worth 8 independent samples and one throw carried 29%, so we stopped them (ln evidence 18.60). Two reasons. A third of the map pointed the wrong way: one of the three runs behind it describes the spins at the moment the pair sings
  134 Hz, the other two at 20 Hz, and for pairs that wobble the angles change in between. And much of the rest came from a handful of lucky throws. A map only decides where we look, so this touches no number we have reported. `corner.py map` now leaves out runs that describe another moment.
  *What we do instead:* walkers draw the map (`code/walk.py`). Three groups of 48 take 400 steps each. They start from three different places: from the samples of LVK's first release that sit on the island (456 of them), from the places where a first round of walkers had ended, and from the finds of our earlier net with their angles taken at the wrong moment, so in bad
  places. If the three groups end up saying the same, the map is good. The bells get this map, and the circles of the two angles are cut open where the map is empty, so that no crowd is cut in two. Three runs with other dice (`--seed 2913`, `2914`, `2915`) throw 8,000 times each, and `corner.py cut` joins them throw by throw.
  *The rule stays:* together they have to be worth 300 independent samples with no throw above 5%, and the thresholds for replacing the number on file are those of 02:05 UTC.
  *What we know as we write this:* the walkers are at step 100 of 400. Our earlier net for the island said ln evidence 18.60 (its first try, 160 independent samples) and 18.71 (220).
- **29 December 2026, 02:43 UTC. Result: the island is 11% of the answer, and the number for GW230723 stays.** The three groups of walkers ended up saying the same: the largest gap between two of them, in any property, is 0.24, and chance alone makes gaps of up to 0.28. They also describe the same island as our earlier net and as LVK's first release (masses, spins, tilts, the angle we see it from:
  gaps of up to 0.16 where chance allows 0.13 to 0.16). One thing differs. The island has two halves that are almost mirror images (the moment of the wobble, `phi_jl`, below or above half a circle). LVK's samples sit almost only on one of them (93%), our recording likes both (40 to 46% on that one).
  With the new map three runs of 8,000 throws are worth 278, 178 and 198 independent samples, with ln evidence 18.69, 18.76 and 18.74. Joined: worth 626, no throw above 1.2%, ln evidence 18.73. The earlier net had said 18.60 and 18.71. So the island is 11.2% (give or take 0.5) of the whole answer.
  *The answer from the two parts:* chi_eff -0.12 in the middle (-0.33 to 0.35), 74.1% backwards, 56.0% clearly, worth 1,748 independent samples. Against the number on file (-0.13, 75.5% and 58.7%) the middle moves by 0.01 and "clearly backwards" by 2.7 points, less than our limits. So the number on file stays, and so does the grade (leaning). Wherever we tell the story
  of GW230723 we show both. The lucky throw of the second run was just that: luck.
- **29 December 2026, 03:11 UTC. Result: the second witness backs all seven.** By how much a merger gets more likely when we listen to Hanford and Livingston together instead of to the better one alone: GW250818 6,200 times, GW241110 1.6 million, GW230723 2.1 million, GW240920 10^12, GW241225 10^24, GW250813 10^30, GW241127 10^58. No factor is below 1, so by the rule of 28 December,
  14:36 UTC no grade changes. That was the last test on our list.
