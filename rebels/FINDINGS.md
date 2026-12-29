# Rebels: what we found (updated 29 December 2026)

Most merging black hole pairs spin roughly the way they circle each other, like a ballroom where everyone
turns together. We looked for the ones that turn against the room.

**In short.** Of 297 published mergers, seven lean clearly backwards. We measured the strongest one, **GW241110**, ourselves from
LIGO's raw recordings, with a different program and our own noise estimate, and got the same answer as LVK:
chi_eff -0.32 and **98.9% backwards**, where LVK's own run with the same waveform has -0.31 and 98.8%. Only 3 of 1,000 ordinary mergers hidden in the same recording look as backwards.
That makes it the strongest candidate in the public catalogue. It does not make it proof: the most backwards-looking of 297 ordinary
mergers would look this strong in about half of all catalogues. Of the other six, four get weaker when their neighbours weigh in (in
LVK's own crowd models), and a fifth, GW241225, when we measure it ourselves. The sixth, GW241127, holds up better, but it was never as clear a case as GW241110.
We also measured 82 half-heard signals for which LVK has published no spins. None of them makes it onto the list. One nearly did, and it shows how easily a bang in a single detector can pass for a backwards pair (section 5).

A spin number here is always `chi_eff`: +1 means both black holes spin with the orbit as fast as they can, -1 means fully against
it, 0 means neither. "Backwards" is below 0, "clearly backwards" is below -0.1.

## 1. GW241110, measured from the raw recordings
All rules were written down and pushed before each test ran ([RULES.md](RULES.md)).

| | Middle value (90% range) | Backwards | Clearly backwards |
|---|---|---|---|
| **Ours** (60,700 waves tried) | -0.32 (-0.51 to -0.07) | **98.9%** | 93.0% |
| Ours, first method (nautilus) | -0.32 (-0.51 to -0.08) | 98.5% | 93.4% |
| Ours, a simpler recipe for the wobble | -0.37 (-0.55 to -0.04) | 96.4% (give or take 2.1) | 93.2% |
| LVK, same waveform | -0.31 (-0.49 to -0.08) | 98.8% | 93.5% |
| LVK, the two other waveforms | -0.35 and -0.34 | 99.2% and 99.5% | 96.2% and 96.3% |

The lighter black hole weighs about half as much as the heavier one (mass ratio 0.51, with a 90% range from 0.30 to 0.89).

**Practice run.** Before we trusted our method we hid 20 fake mergers with known spins in the recording and measured them like the
real one. The rule: our 90% range has to hold the truth at least 16 times.
Our first method (nautilus) managed 15 of 19 (we first counted 16; a sharper way of scoring took one away). Among its misses were the three fakes that spin most backwards, the very kind we
are after. So we built a second method (`code/rounds.py`) and gave it the same 20 fakes: **18 of 20**, and 15 of 15 without the five fakes
we built it on. One of the two misses is a fake at the very edge of what the test allows. Everything below is measured with the second method.

**Known answers.** We also measured 29 faint mergers that LVK has published, the same way. All 29 land in the inner half of LVK's range. On average our spin differs by 0.02, and our ranges are as wide as
theirs (`code/plot_known.py`). The 26 heavy ones went through twice, because we sharpened the method for them on the way (section 10), and both times all of them agreed.

![Our spins next to LVK's](figures/ours_vs_lvk.png)

**False alarm test.** We took ordinary mergers that are easy to mistake for GW241110: the same weights and the same loudness, but no spin, or a spin along the orbit. We hid 1,000 of
them in the same 68 minutes and measured them all, and GW241110, with one fast yardstick (`code/false_alarm_test.py`). **3 of 1,000** look as backwards as GW241110. Our limit was 10.
One of the three sits on a loud bang in the recording. Then we measured the ten that had fooled the yardstick most the slow way, exactly like GW241110 (`results/checks/false_alarm_second_look.csv`). One of them comes out at least as backwards as GW241110 (99.2%), another one at least as clearly backwards (93.2%), and none is both. The one on the bang drops to 32%, because the full method leaves a detector out when it bangs.
The catalogue number belongs next to it: in a sky without a single backwards pair, the best of 297 ordinary mergers would look at
least this strong in 54% of all catalogues (`code/mirror_universe.py`). [Tenorio and Gerosa](https://arxiv.org/abs/2601.02467)
raised this doubt about GW241110 before us: about 70% of the mergers that look exceptionally backwards in their made-up catalogues are not.

**An oval orbit?** An oval orbit can imitate a backwards spin. We compared the recording with 935 pairs on oval orbits
(SEOBNRv5EHM, eccentricity up to 0.3 at 20 Hz). 99.1% of the answer stays backwards, and the best ordinary oval
pair fits worse by 5 in ln likelihood.

**Somebody else's noise curve, or detectors that are slightly out of tune?** (`code/out_of_tune.py`) Neither changes the answer. With LVK's own noise curves it is 99.1%
backwards and 94% clearly. We also mistuned all detectors at random twelve times, by as much as LVK says its calibration may be off: 98.8 to 99.0% each time.

**One detector, one band of notes at a time.** First the full measurement, then the fast yardstick (`code/one_at_a_time.py`), which leaves out the wobble of the orbit
and so sounds surer than it should:

| | Backwards, full measurement | Backwards, yardstick |
|---|---|---|
| Both detectors (and Virgo in the full one) | 98.9% | 99.3% |
| Hanford alone / Livingston alone | 85% / 75% | 95% / 90% |
| Without 20-40 Hz, 40-80 Hz, 80-160 Hz | | 98.6%, 99.4%, 98.2% |
| Without everything above 160 Hz | | **57%** |

Each detector leans the same way, but it takes the two together to make the case: listening to both makes a merger 1.6 million times more likely than listening to the better one alone (section 5 shows why that matters). Virgo carries none of this. Without it we get -0.33 (-0.51 to -0.10) and 98.9%. The last line is the weak spot. Is that suspicious? We hid 100 pairs like GW241110
that really do spin backwards and muted the same notes. Their middle answer also falls, from 81% to 55%. So the notes above 160 Hz are simply where such a pair
shows its spin.

## 2. The other six
We measured all seven the same way. **Do two programs get the same answer from the same recording?** LVK's run and ours use the same waveform and the same
starting assumptions. What differs is the program, the way it searches, and the noise curve: ours is the usual level over the whole hour or so, LVK's is fitted to the seconds
around the merger. So we also weighed our answer again with LVK's noise curve (`code/out_of_tune.py`). Each cell holds the middle chi_eff and its 90% range, then the
chances (%) for backwards and for clearly backwards.

| Merger | LVK | Ours | Ours, with LVK's noise curve |
|---|---|---|---|
| GW241110 | -0.31 (-0.49 to -0.08), 98.8 / 94 | -0.32 (-0.51 to -0.07), 98.9 / 93 | -0.32 (-0.50 to -0.08), 99.1 / 94 |
| GW241225 | -0.17 (-0.40 to 0.03), 91.5 / 71 | -0.10 (-0.32 to 0.12), 76.8 / 48 | -0.15 (-0.37 to 0.06), 88.2 / 66 |
| GW230723 | -0.17 (-0.33 to 0.02), 92.8 / 72 | -0.13 (-0.33 to 0.33), 75.5 / 59 | -0.14 (-0.33 to 0.18), 81.2 / 63 |
| GW241127 | -0.16 (-0.31 to -0.04), 98.3 / 79 | -0.19 (-0.35 to -0.07), 99.4 / 89 | -0.19 (-0.35 to -0.05), 98.0 / 85 |
| GW250818 | -0.17 (-0.37 to 0.02), 92.9 / 72 | -0.18 (-0.35 to -0.01), 95.8 / 77 | -0.19 (-0.37 to 0.01), 94.1 / 77 |
| GW250813 | -0.17 (-0.33 to -0.03), 98.5 / 80 | -0.19 (-0.34 to -0.05), 99.0 / 84 | -0.18 (-0.34 to -0.05), 99.0 / 85 |
| GW240920 | -0.09 (-0.25 to 0.10), 80.3 / 47 | -0.14 (-0.28 to 0.05), 89.5 / 65 | -0.11 (-0.27 to 0.20), 81.6 / 52 |

- For four of the seven the middle values agree to within about 0.03.
- **GW241225 and GW240920 hang on the noise.** With LVK's curve GW241225 moves most of the way to LVK's answer. For GW240920 the two curves are within 15% of each other everywhere, and still the chance for backwards moves
  from 90% to 82%. So for the weaker suspects the last ten percentage points belong to whoever draws the noise curve.
- **It is the noise, not our search.** We took 2,500 of LVK's own samples of each merger and let each one count by how much better it fits with our noise curve than with LVK's (`code/lvk_samples.py`).
  That skips our search completely. GW241110 comes out at 98.7% backwards that way, GW240920 at 87%, and the next four within 4 points of our own answers.

**GW230723 can be told in two ways.** The first is the light pair in the table, and it leans backwards. The second is a pair that wobbles hard, that we see from the side, and that mostly spins *forwards*. Its clearest cases live on a small island far away from the main answer: they are heavier (chirp mass 16.4 suns as heard on Earth instead of 14.9),
with a chi_eff of about +0.34, and nothing fits the recording better than the best of them. About the first kind everybody agrees: it is 95 to 97% backwards in all our runs, and 95% in LVK's samples. The second kind is only about 26% backwards. What is hard to measure is how much the second kind weighs, because it hides in a thin, far corner.
Our first look gave it 8% and called GW230723 94% backwards. So we measured again with a net that gets a map from LVK's samples before it throws (`code/bells.py`), and a third time with one net for each side of the gap in front of the island (`code/corner.py`). What they catch counts only by our own fits. The second story now weighs 29% with the map
and 36% with the two nets.

Then we threw the net with the map a second time, with other dice, and got 62% backwards instead of 75%. The reason was one lucky throw: it hit the island and carried a fifth of the whole answer. An answer should not hang on one throw, so we weighed the island on its own. 144 walkers drew a map of it first (`code/walk.py`). They set out from
three different places, one of them LVK's first release, and ended up describing the same island. With that map, three runs with different dice agree: the island is 11% of the answer, now on 626 independent samples. For the rest our two runs had agreed all along (83 and 84% backwards). Together that makes 74% backwards and 56% clearly. We had
agreed beforehand how far a new answer may be off before it replaces the old one, and this one is well within that, so our table keeps its number ([RULES.md](RULES.md), 29 December).

| GW230723, who looked | The island alone | Backwards | Clearly backwards |
|---|---|---|---|
| LVK, first release (August 2025) | 3.0% | 90% | 72% |
| The same samples, with our noise curve | 7.1% | 85% | 68% |
| LVK today (release of May 2026) | 0.1% | 93% | 73% |
| Ours, first look | 0.4% | 94% | 74% |
| Ours, one net for each side | 11% | 71% | 54% |
| **Ours, with the map (this one counts)** | **9%** | **75%** | **59%** |
| The same with other dice (hangs on one lucky throw) | 26% | 62% | 45% |
| Ours, the island weighed on its own | 11% | 74% | 56% |
| The same samples, with LVK's noise curve | 4% | 81% | 63% |

So we say three in four. LVK's samples give the second story only 8 to 10%. Who is right? About where the island lies and what lives there we agree. Three things speak for our number. The sum behind it holds up when we do it again from scratch, with a million darts for each pair (76% backwards and 59% clearly, see below). We don't simply have a soft spot for pairs that wobble and are seen
from the side: for GW250813 LVK gives them 38% and we 36%, for GW240920 it is 9% and 5%, for GW241225 3% and 10% (`results/checks/seen_from_the_side.json`). And LVK's two releases differ by a factor of 30 on the island, with the same kind of waves and the same noise curve, so it seems to be hard to find for their program too. Still, two programs that disagree are two programs that
disagree, and we would like somebody from outside to look at this one.

We are not the first on the island. [Xu and others](https://arxiv.org/abs/2512.19513) saw it in LVK's first release, and they found that it shrinks with two newer kinds of waves. That would make GW230723 more backwards again. The other six have no second story that spins the other way: in LVK's samples, with two kinds
of waves each, every one of them is a single hill (`results/checks/hills.json`). We used the map for GW240920 too, because its second measurement leaned on one lucky throw. That gives 88% backwards and 61% clearly, close enough to the first look (90% and 65%) for the
first look to stay, by the rule we wrote before the second measurements ([RULES.md](RULES.md), 28 December, 13:00 UTC).

**The sum behind every number, done again by throwing darts.** How well does a pair of black holes fit a recording? To answer that, a program has to add up the fit over every distance, every direction in the sky, every angle and every moment of the merger. cogwheel uses a clever shortcut for this sum, and all our numbers rest on it. So we wrote
the sum once more, without the shortcut (`code/darts.py`): a million random darts for each pair of holes. Then we took about 125 pairs from each of our seven answers and let them count by the darts' fits instead.

| Merger | Backwards / clearly, our run | The same, with the darts' fits |
|---|---|---|
| GW241110 | 98.9 / 93 | 98.9 / 93 |
| GW241225 | 77 / 48 | 78 / 50 |
| GW230723 | 75 / 59 | 76 / 59 |
| GW241127 | 99.4 / 89 | 99.7 / 91 |
| GW250818 | 96 / 77 | 96 / 77 |
| GW250813 | 99.0 / 84 | 99.0 / 85 |
| GW240920 | 90 / 65 | 90 / 64 |

The two sums agree. No chance moves by more than 2.3 points, and all grades stay. For the pairs in GW230723's second story they differ by 0.01 on average (ln likelihood), and on its island by 0.06, so those 29% are no slip in the sum. The closest call is GW241225, a hair below even in our run and a hair above it with the darts.
By our rule the run counts, so it stays open. The check is weakest for the two loudest, GW241127 and GW250813, where only about ten of a million darts land close enough to count. All 858 pairs are in `results/checks/darts.csv`.

**Two health checks on every run.** Our program compares each wave with the recording by a shortcut. For all 291 runs that count we did a part of it again without the shortcut (`code/shortcut_check.py`). For half of them the two fits are within 0.003 of each other (ln likelihood), and where the shortcut is off by more than 0.1, the exact calculation moves no chance that we quote by more than 1.3 points. The second check asks
whether an answer hangs on a few lucky throws (`code/tail_check.py`). For six of the seven it does not. For GW230723 it does, a little, and that is why we weighed the island again. The tables are `shortcut.csv`, `long_way.csv` and `tail.csv` in `results/checks/`.

**Every test side by side.** Each number is the chance (%) that the pair spins **clearly** backwards. In brackets: backwards at all. LVK's own column uses
the waveform that LVK trusts most for that merger, so it differs a little from the table above.

| Merger (suns) | Lighter / heavier | LVK's data alone | **Our own measurement** | Other waveforms, muted notes | LVK's two crowd models | Our harshest crowd | Grade |
|---|---|---|---|---|---|---|---|
| **GW241110** (16 + 8) | 0.52 | 96 (99.5) | **93 (98.9)** | 91-96 | 94 / 92 | 92 (76-95) | strong |
| GW241225 (59 + 36) | 0.62 | 84 (96) | **48 (77)** | 65-86 | 87 / 83 | 70 (37-81) | open |
| GW230723 (17 + 11) | 0.65 | 78 (95) | 59 (75) | 69-78 | 65 / 65 | 53 (23-70) | leaning |
| GW241127 (58 + 26) | 0.44 | 65 (93) | 89 (99.4) | 60-92 | 71 / 68 | 46 (18-60) | leaning |
| GW250818 (19 + 9) | 0.49 | 72 (93) | 77 (96) | 51-77 | 51 / 52 | 44 (17-63) | leaning |
| GW250813 (34 + 29) | 0.85 | 83 (**99.1**) | 84 (99.0) | 73-90 | 21 / 50 | 24 (3-54) | open |
| GW240920 (23 + 13) | 0.57 | 66 (92) | 65 (90) | 45-66 | 19 / 32 | 5 (0-16) | open |

- **Crowd models:** the same data, read with the expectation that a merger resembles its neighbours. LVK published two such models
  (ChiEffMixture and GTwoU). Our harshest crowd assumes that ordinary pairs can never spin backwards.
- **GW250813** shows why the neighbours matter. Alone, its data say 99.1% backwards. In LVK's crowds that is 91% and 97%, in our harshest
  one **29%** (3-65). GW241110 judged by a crowd that never met it drops from 92% to 78% (25-95) for clearly backwards.
- **GW241225 is where we part ways with LVK.** Hanford's lowest notes (20 to 40 Hz) were louder than usual there for four seconds, with 1.3 to 2.3 times the usual energy,
  and back to normal in the last second before the merger (`code/noise_near.py`). LVK's noise curve includes that patch, ours does not: at those notes theirs is
  1.5 times ours. LVK has the better argument here, because its curve knows about the loud patch. But a rebel that comes and goes with the background is not one we can call.
- **Grades** use the worst answer among LVK's data, our own measurement, the other waveforms, the muted notes and LVK's two crowds: strong = 90% or
  more, leaning = better than even, open = worse than even. We chose these limits after seeing LVK's numbers. Our own measurements came later and
  lowered one grade: GW241225 went from leaning to open.
- **How the seven were picked:** odds of more than 10 to 1 for backwards, and better than even for clearly backwards.
- Spin and mass ratio pull on each other. A pair with a much lighter partner can look backwards when it is not. For six of the seven LVK gives a
  partner lighter than 0.3 of the other a chance of 4% or less. For GW241127 it depends on the waveform: 0 to 3% with three of them, 32% with the one we use
  (we get 29%). Leaving those pairs out moves our answer for it from 89% to 88% clearly backwards.

## 3. Is it the black holes, or is it a glitch?
Three tests on each of the 19 detector recordings we could use (`code/glitch_check.py`): does anything nearby rival the chirp, does
every band of notes carry its share, and is anything left once the chirp is subtracted?

- **None of the seven looks like a glitch.** The band test gives 0.6 to 1.6 where pure noise gives about 1.
- **Would we have noticed one?** Six fake glitches of three strengths, hidden in two of the recordings, were all found at the right
  moment and pitch.
- **Two footnotes.** GW230723 has a low rumble in Hanford 2.2 seconds before the merger. GW250818 has a small blip in Livingston right
  after it, the kind that 19 tries should turn up once.
- This matters. For an older backwards candidate, GW191109, the sign of the spin hangs on how one glitch in Livingston is removed
  ([arXiv:2409.03912](https://arxiv.org/abs/2409.03912)).

## 4. How many rebels would luck make?
We simulated 20,000 catalogues in which no black hole spins backwards and gave each merger its own measurement noise. They contain
**5.6** fake rebels on average (2 to 10). We see seven. So the count is not a finding.

These simulations have to assume how far noise can push an answer. Usually we let it push by the whole spread of each measurement. Two other sensible choices give 4.4 and 5.6 fakes, and a chance between 43 and 62% that luck alone makes one as strong as GW241110
(`code/crowd_test.py`). So "about half" is as exact as that number gets.

One mass range does stand out. Between 12 and 20 suns we see three rebels where luck makes 0.3 (p = 0.004, or 0.009 after trying every
possible range). It leans on GW241110: without it, two against 0.27.

**A question we stumbled over.** We also ran the simulation with LVK's two crowds, wrong-way spinners included. Both make far more suspects than we see: 22 to 25 on average, where the real list has seven. Seven or fewer came up in at most 1 of 500 made-up catalogues. So either both crowds hold too many pairs
that spin hard against their orbit, or our picture of the noise is too simple (it lets an answer slip as far down as up). We can't tell which, and we only saw this at the very end, so we file it as a question. If the crowds are the reason, then the crowd column in section 2 is too kind to the rebels.

## 5. The half-heard signals
LVK's search programs also keep lists of signals that are too weak to count as detections. For 82 of those from 2024 and 2025 LVK itself thinks two black holes are more likely than noise, and it has published no spins for them. We measured all 82 the same way as
the seven. Next to them we measured 50 fakes whose answer we know, and 40 pieces of recording that are almost surely noise ([rules](FAINT_RULES.md), [tables](results/faint/)). If LVK's estimates are right, about 57 of the 82 are real mergers and 25 are noise.

![82 half-heard signals next to 40 pieces of noise, each from the most backwards to the most forwards](figures/half_heard.png)

*Blue: passes the cut that picked the seven, odds of more than 10 to 1 for backwards and better than even for clearly backwards.*

**None of the 82 makes the list.** The most backwards one, GW240923_000715, gets to 82%, and the cut asks for 91%. On average the 82 lean slightly forwards (+0.07), like ordinary mergers do.

**A quiet list is not an empty one.** We hid the 50 fakes in the recordings of these signals, with the same weights and the same loudness. For 45 of them our 90% range holds the truth, which is what a perfect method gets on average. But of the 15 fakes that spin strongly
against their orbit (below -0.3) only two pass the cut. The starting assumptions expect small spins, and a signal this faint is not loud enough to argue. By LVK's two crowd models one or two real pairs in this list should have made it through, so finding none is no surprise. There may well be rebels among the 82. We just can't point at them.

**Noise can dress up as a rebel.** Five of the 40 pieces of noise pass the very cut that none of the 82 passes. LVK gives each of them a chance of 3% or less of being real. All five are loud bangs, and they give themselves away: our net never settles on them. Each of these answers rests on one to eight independent samples, where 34 of the other 35 rest on more than a hundred.
So a backwards spin in a faint, heavy signal says very little on its own. If the noise in the list of 82 were like these 40 pieces, about three false suspects should have turned up there as well. None did, so LVK's search programs seem to have thrown out most of the bangs before they gave a signal a good chance.

**The second witness.** So how do you tell a merger from a bang? When a real merger passes, both LIGO detectors hear it, so the second recording should make the case stronger. A bang happens in one place only. We checked how much stronger the case gets when we listen to both detectors instead of the better one alone (`results/checks/second_witness.json`).

![The second detector makes the case for real mergers thousands to millions of times stronger, and for noise it makes it weaker](figures/second_witness.png)

For GW241110 the two together make a merger 1.6 million times more likely than the better one alone. For the other six suspects the factor is at least 6,200. For the six known faint mergers closest to GW240408 in weight the factor is between 6,800 and 260 million. In all five pieces of noise, three of the loud bangs among them, the second detector makes the case *weaker*, and so it does for GW240408. (For the three bangs the size is rough, because our net never settles on them.)
We thought of this test after we had seen GW240408, so there it is an explanation, not a verdict. The five pieces of noise were picked by a rule before the test ran.

**The signal that nearly fooled us.** In our first round one of the 82 did pass the cut, GW240408_081753, with 99% backwards. Two faults of our own had put it there (section 10). With both repaired it came out between 68 and 78% in three runs, and that is no suspect any more.
The picture shows what it is made of. Above is a real merger that is just as heavy and just as faint, and both detectors hear it equally well. Below, Hanford records one hard swing, seven times stronger than its usual noise, and Livingston hears next to nothing: for this signal
the second witness does not make the case stronger at all (a factor of 0.7). The two detectors are built almost parallel, so only about 1 in 80 real mergers would sound that lopsided.

![A real merger rings in both detectors. GW240408 is one hard swing in Hanford](figures/lookalike.png)

There is a lesson in it for anyone who hunts wrong-way spins. A pair that spins backwards falls together early, so a heavy one is heard only as a short thump, and a bang in a detector sounds the same.
Others have warned about this ([1901.05093](https://arxiv.org/abs/1901.05093)).

## 6. Our own search, without LVK's lists
Everything above starts from a list that LVK made. So we also took raw recordings that nobody had chosen, and listened to all of them ourselves before we opened any list ([rules](SEARCH_RULES.md), `code/search/`).
A lottery picked the days: 13 to 21 June 2025, 115 recordings, 3.93 days with both LIGO detectors on. Our search gives backwards pairs as much room as ordinary ones. We do not tell it that they are rare.

![What noise makes, what we heard in four days, and how loud our seven are for the same search](figures/our_search.png)

**A silent week.** We heard nothing that noise could not make: no find, no maybe. We saved that empty list first and then opened LVK's. It is empty too. LVK has not published a single merger from those days, and none of its half-heard signals
that we listened to is more likely real than noise. Two or three mergers would have been normal. The lottery gave us one of the quiet stretches, which happen about one time in ten.

**What is an empty list worth?** We had hidden 200 fake mergers in ten of the recordings. Above a loudness of 10 our search heard 98 of 110, and backwards pairs are about as easy to find as ordinary ones:

| Loudness | Backwards (chi_eff below -0.1) | The others |
|---|---|---|
| 7 to 8.5 | 4 of 14 | 3 of 18 |
| 8.5 to 10 | 17 of 28 | 11 of 30 |
| 10 to 12 | 29 of 33 | 20 of 22 |
| 12 to 14 | 28 of 33 | 21 of 22 |

**Would it hear a real rebel?** A silent week cannot tell, so we added one more test. The same search, unchanged, listened to the 68 minutes around each of our seven, without a hint. It hears all seven, each as the loudest thing in its recording.
Five are finds. GW241110 and GW230723, the two that sound quietest to it, are maybes: for a search as simple as ours, noise makes something this loud once in 15 days and once in 5 days. We knew where the seven are, so this is no discovery.
It shows that a program written from scratch, which has never seen a list, points at the same moments.

**What would a bigger search take?** These four days kept one processor core busy for five hours. All 221 days of O4b and O4c with both detectors on would keep a computer like ours (four cores) busy for about three days.

## 7. Where rebels live (published by others first)
How spins change with mass is **not our discovery**. LVK's population papers ([2605.27226](https://arxiv.org/abs/2605.27226),
[2612.23189](https://arxiv.org/abs/2612.23189)) find two mass ranges where spins get messier: roughly 12-20 suns, and above about 40.
Flanagan and others ([2606.14472](https://arxiv.org/abs/2606.14472)) also find two, at about 18-30 suns and above about 45. A second paper
by much of the same team ([2607.00565](https://arxiv.org/abs/2607.00565)) looks only at the lighter change and places it near 15 suns.
Varun Mathur ([@twobitapps](https://skydex.org)) has compared the share of pairs below -0.1 with birth kicks on Skydex. Our own fit, which also
corrects for what detectors miss:

| Heavier black hole | Share clearly backwards, our strict model | LVK's GTwoU / ChiEffMixture |
|---|---|---|
| 12-20 suns | 9% (2-20) | 23% / 33% (at 16 suns) |
| 20-45 | 1% (0.1-5) | 12% / 2% (at 34 suns) |
| above 45 | 15% (4-27) | 25% / 34% (at 59 suns) |

A population with wrong-way spins beats one without by **39 to 1** (31 to 46, depending on the assumed masses). That leans on single
mergers: without GW241110 it is 3 to 1, without GW241225 10 to 1, without GW250813 31 to 1. Allowing wrong-way spins only above 45 suns
gives 10 to 1, only at 12-20 suns 0.3 to 1. A lean, not a proof.

## 8. What it could mean
Pairs born together from two stars should spin roughly with their orbit. Black holes that met later, in a crowded star cluster, can point
any way. So a backwards spin hints at strangers who met. It cannot prove it for any single pair.

**Family history, a first look** (`code/family.py`). A black hole that was itself born in a merger spins at about 0.7, whatever its parents
did. So a heavier partner that spins fast may be the child of an earlier merger. For three of the seven that story explains the data 4 to 35
times better than two ordinary black holes that met in a crowd: GW241127 (8 to 35 times), GW241110 (5 to 29) and GW241225 (4 to 25). The range
depends on how fast ordinary black holes spin. Children are rarer than ordinary pairs, about 1 in 7
([2601.07908](https://arxiv.org/abs/2601.07908)), and that eats up much of it. For the other four the data cannot tell.
Others got there first for two of the three: He and others for GW241110 ([2607.04663](https://arxiv.org/abs/2607.04663)), Gibson and
others for GW241127 ([2608.24822](https://arxiv.org/abs/2608.24822)).

Plunkett and others ([2601.07908](https://arxiv.org/abs/2601.07908)) find that such families gather near 16 suns and above about 46. Five of the seven
sit there. GW250813 and GW240920, the two that the crowds talk us out of, do not. That is partly built in, because the crowd models that grade them have learned
the same pattern.

## 9. A bet that the next observing run can settle
LVK's two crowd models disagree about pairs between 20 and 45 suns, and that is what makes GW250813 a rebel or not. Of the next 150
mergers in that range, ChiEffMixture expects about **4** clearly backwards (1.5-8), GTwoU about **15** (7-25). Today's data favour
the first by 7 to 1. 150 more mergers have a 53% chance to settle it at 10 to 1 (`code/bet.py`, `results/checks/bet.json`).
The half-heard signals of section 5 are not part of the bet. The 30 of them between 20 and 45 suns lean the same way, 1.9 to 1 for ChiEffMixture, counting each only as much as LVK believes in it.

## 10. Faults we found in our own work
Our measurements disagreed with known answers more than once. Each time the fault was ours, and each fix was written down in
[RULES.md](RULES.md) or [FAINT_RULES.md](FAINT_RULES.md) before we measured again.
- **Our first method was too sure of itself.** It found 15 of 19 hidden fakes and missed the three that spin most backwards. The
  second method catches them better: 18 of 20.
- **A bang next to a fake.** One practice merger sat 0.7 seconds from a bang in Virgo, 150 times louder than its usual noise, and neither method could settle on it.
  Now a detector with a bang that close is left out. None of the seven has one.
- **We described heavy pairs too late.** The orbit of a wobbling pair keeps turning, so its spins have to be described at some moment. Our program took
  the average note of the signal. For a pair of 125 suns that is a moment when the two have all but merged, and LVK's recipe cannot follow them there.
  It gave up on a quarter of all pairs and got others slightly wrong (`code/reference_note.py`). GW241225 gave it away: we first got 45% backwards where LVK
  has 89 to 96%. Heavy pairs are now described at 20 Hz, as LVK does it. The first answers are in `results/checks/heavy_first_try.json`.
- **We let the universe stand still.** We say that we start from the same assumptions as LVK. For the distance that was not true: our program lets mergers simply grow in number
  with the volume, while LVK lets the universe expand, which makes far mergers rarer. It showed as a small push forwards in 23 of the first 26 mergers with a published answer, 0.045 on average.
  Weighed with LVK's distances (`code/distances.py`) it is 0.017. For the seven it changes little: most move by less than 0.01, GW241225 by 0.02 (72% backwards before, 77% now). Both versions are in `results/own/`.
- **We threw away our best ear.** GW240507_041632 is one of the mergers with a published answer that we use as a test. We got +0.33 where LVK says 0.00.
  Livingston, the detector that heard it best, had gone off 20 seconds after the merger, and our script dropped every detector with less than 33 seconds of
  recording left. Measured again with all three detectors it says +0.03 (-0.18 to +0.20). LVK has 0.00 (-0.25 to +0.19).
- **We listened to a detector in a storm.** For another test merger, GW250702_133200, Hanford's lowest notes carried more than 200 times their usual energy, and our program gave up.
  A detector now starts above such a rumble, or is left out if it reaches too high.
- **We trusted a detector that had been through a night of bangs.** During GW240407_061416 Virgo banged every 10 to 60 seconds. That spoiled our idea of its usual noise, and the
  measurement broke down. A detector is now left out when its noise curve cannot be right. Rumbles, bangs and spoiled noise curves together concern eight of the 82 half-heard signals.
- **We looked for pairs too heavy to be heard.** For two of the 82 our program searched up to 14 times the weight that LVK's search had found. Pairs like that merge below the lowest note
  a detector can hear, so any answer fits. One measurement broke down and the other came out distorted. The range now ends at five times, and a wave with nothing left above that note counts as silence
  instead of stopping the program.
- **One overtone went wrong when it was asked for alone.** Our program asks for the overtones of a wave one by one. For pairs above about 140 suns one of them then came out wrong,
  and the whole wave was off by about 1%, in single cases by up to 24%. We only found out because we wanted the program to run faster. Now all overtones come out of one call, which is
  how LVK does it (`code/split_waves.c`). None of the seven is that heavy. Twelve of the 29 test mergers are, so we measured those again. The middle values moved by 0.05 or less, and all twelve still agree with LVK.
- **The wave we compare with turned over.** This one nearly fooled us. To save time, our program compares every wave with one reference wave. For some heavy pairs that spin hard against their
  orbit, LVK's recipe turns this one wave over on the way, like a film that suddenly runs mirrored, and from that note on every comparison is off (`code/reference_flip.py`). It hit hardest the one half-heard
  signal that had made our list: GW240408_081753 went from -0.57 and 100% clearly backwards to -0.44 and 99%. What gave it away was the best fit, which was far better in the quick calculation than in the slow, exact one. The reference is now made with a recipe that cannot turn over.
  We then checked every measurement we had made against the exact calculation (`code/shortcut_check.py`). GW241110, the other six, the practice run and the 29 known mergers were never affected. Five of the 82
  half-heard signals and six of the 50 fakes were, and all eleven were measured again. The old answers are in `results/checks/flipped_reference.json`.
- **Our net missed a corner.** A short, heavy chirp can be told in two ways that fit almost equally well: two similar holes that spin backwards, seen from above, or an unequal pair whose orbit wobbles,
  seen from the side. It is like a shadow on the wall that two quite different things could cast. The second story often fits a little better, but it hides in a narrow corner, and our net rarely landed there. So some heavy
  signals came out too backwards, and nothing in the output gave it away. One close call did: GW240411_074140 looked weaker each time we checked, 69% backwards at first and 52% in the end. GW240408_081753, our only suspect until then,
  fell from 99% backwards to between 68 and 78% in three new runs. Now a hundred scouts explore every
  corner before the net is thrown (`code/rounds.py`). We tested that on a puzzle whose answer we know (`code/two_stories.py`), then measured every heavy signal again: half-heard ones, fakes, noise and known mergers. We also gave all seven rebels a second measurement.
  For light, long signals the old net and the new one agree in all cases but one (GW230723, section 2), and the old one is quicker, so those kept their answers. If it missed something there, it was pairs that wobble and are seen from the side. Their chi_eff is mostly close to zero, so without them a signal that leans backwards looks more backwards than it is, not less. So "none of the 82" stands.
- **We only trusted the last net.** When a net rests on a few lucky throws, our program throws it away and makes a new one. That sounds careful. But a net that misses a far island looks calm, because it doesn't know what it is missing, and a net that hits it looks lucky.
  So the rule can favour the nets that missed. GW230723 showed us: from net to net it jumped between 60 and 91% backwards. For it and for GW240920 we then used a net with a map, and there every throw counts once the net is made. We also check every answer
  for lucky throws (`code/tail_check.py`).
- **A map with angles from two different moments.** To weigh the island of GW230723 (section 2) we first drew the map from our own finds. A third of them described the spins at the moment the pair sings 134 Hz, the others at 20 Hz, and a pair that wobbles turns in between. The net threw 2,000 times and caught almost nothing.
  A map only says where to look, so no number was touched. The walkers' map has one moment for everybody.
- **Our window was too narrow.** To find the moment of a merger, our program looks 0.07 seconds to either side of a first guess. For most pairs that is plenty. For a few of the heaviest and faintest the guess itself is off by almost as much,
  so the best answers sat at the edge of the window or just behind it. One half-heard signal, GW240527_150907, came out 99.8% backwards that way and would have made our list. With a window twice as wide it is 62%. The check against the exact
  calculation caught it, and that check now also looks at the samples nearest to the edge. Whatever it marked was measured again. None of the seven is anywhere near the edge.
- **We blamed the wrong program.** When we did cogwheel's big sum again from scratch (section 2), our darts found up to twice as much for some pairs in GW241110. For a quarter of an hour we thought that cogwheel leaves something out, and wrote so in [RULES.md](RULES.md). Then we looked where the extra came from. GW241110 reached Hanford 10 milliseconds
  after Livingston, almost the longest delay that light allows, and our darts were too coarse at that very edge. With finer steps the two agree. Later the darts slipped once more: their table ended below the loudness of GW241127. That changed no chance, and it is fixed.

## 11. What changed since the first version
- **"Firm" is gone.** GW241110 is the strongest candidate, not a firm detection of a backwards pair.
- **GW250813 is no longer one of "two that hold up best".** We now ask the harder question, clearly backwards, and there its neighbours
  pull it down to 21-50%.
- **The odds "16 to 41 to 1" are now 39 to 1, and we say what they lean on.** The old numbers had a mistake in the correction for what
  detectors miss: it ignored the weights that come with LVK's test signals.
- Our first measuring method, with its quick settings, gave answers that were too narrow. The practice run caught it.
- "Two rebel districts" is not our headline. The pattern was already published.
- "Noise gives about seven" was too high. It is 5.6.

## 12. Limits
- We use 297 of the 298 mergers on LVK's list. We leave out GW190814, whose lighter object (2.6 suns) may not be a black hole.
- LVK's starting assumptions expect small spins. That pulls every answer towards zero, ours too, because we use the same ones.
- Our own measurements leave out the uncertainty of LIGO's calibration. We checked what it does only for GW241110 (section 1).
- The mass ranges follow published analyses of the same data, so they are not an independent choice.
- The correction for what detectors miss assumes a fixed mass and distance distribution. We varied its slope.
- No professional astronomer has reviewed this.

![Every merger's effective spin against mass](figures/rebels_census.png)

## Files
- `RULES.md`, `FAINT_RULES.md`, `SEARCH_RULES.md` the rules, written before the tests, with every later change dated
- `results/own/` our own measurements, `results/scorecard.csv` the table in section 2, `results/checks/` the raw output of every test
- `results/census.csv` all 302 events, `results/waveform_check.csv` every waveform model
- `results/selection/` the population fits with the correction for what detectors miss, `results/hier_fit_*.json` without it
