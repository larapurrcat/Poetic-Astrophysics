# The rules for our own search, written down before we drew the recordings

Everything else in this folder starts from a list that LVK made. This part does not. We take a piece of raw recording that
nobody chose, listen to all of it ourselves, and write down what we hear before we open any list. Changes go below the last
line, with a date and a reason.

**Written on 27 December 2026.** `chi_eff` is the effective spin: above zero, two black holes spin with their orbit; below
zero, against it. *Clearly backwards* means below -0.1.

## What we had already seen
The first version of the search ran on one recording, the 68 minutes around GW241110. It was not told where to look and put
GW241110 first. We also hid 20 fake mergers in that recording: it heard 13 of them well. Of
the seven it missed, four were quiet, one sat on a bang, one was seen edge-on and one was almost silent in Hanford. No other
recording has been searched.

## Where we listen
Four days of recordings in which Hanford and Livingston were both on. The start is drawn by lot from the 19 months of the
runs O4b and O4c (`code/search/lot.py`). The seed of the draw is today's date, 20261227, so that it cannot be a lucky pick
either.

## How we listen
- `code/search/bank.py` makes the waves: black hole pairs with a chirp mass of 7 to 50 suns, a mass ratio of 0.25 to 1 and
  chi_eff from -0.9 to +0.6. Backwards pairs get as much room as ordinary ones. That is the point of doing it ourselves: we do not
  tell the search that backwards pairs are rare.
- `code/search/scan.py` slides all of them along both recordings and keeps the moments when the same wave stands out in both
  detectors within the time a gravitational wave needs to travel between them. Then it checks that every part of the wave is as loud as
  it should be, which bangs in the detector fail.
- To learn what noise can do, it repeats this 108 times with one recording shifted by seconds. Whatever lines up then is
  chance. The real mergers stay in while we do this, so our false alarm rates err on the pessimistic side.

## What counts
- **A find:** noise makes something this loud less than once in 100 days. In four days, luck should fake 0.04 of those.
- **A maybe:** less than once in four days. Luck should fake about one.
- The list of finds and maybes is saved here, with its date, **before** we compare it with LVK's lists. Then we count: which
  of LVK's mergers did we hear, which did we miss, and do we have any that LVK does not?
- Every find is measured with `code/measure.py`. If it looks backwards by the cut that picked the seven, it gets the same tests.

## What we would miss
200 fake mergers, hidden in ten of the recordings: loudness 7 to 14, chi_eff from -0.8 to +0.5, wobble and higher notes
included. How many do we find, and are backwards pairs as easy to find as ordinary ones?

## What we expect
LVK found 130 mergers in the 221 days of O4b and O4c when both detectors were on, so there should be two or three in our four
days. Our search is much simpler than LVK's, so one or two finds would be a good result. About one merger in forty looks
backwards, so a new rebel in four days would be a surprise. The point is to show that we can hear mergers without a list, and
to learn what a bigger search would take.

---
## Changes after this point

- **27 December 2026, 23:28 UTC.** Finds are measured with the new method in `code/rounds.py` (`measure.py --net 1000`), for the reason
  given in [RULES.md](RULES.md). Nothing had been searched yet, apart from the 68 minutes around GW241110 that showed that the search works.
- **28 December 2026, 02:26 UTC.** The hidden fakes above a chirp mass of 16 suns have their spins described at 20 Hz instead of 70 Hz, for the reason given in
  [RULES.md](RULES.md). The 200 fakes stay the same, and nothing had been searched yet.
- **28 December 2026, 08:25 UTC.** A slip, before anything was searched. The lot fell on 13 to 21 June 2025, and one of the 82 half-heard signals of
  [FAINT_RULES.md](FAINT_RULES.md) comes from those days: GW250619_203353. We had seen its name and our spin for it (+0.22, -0.23 to +0.65) before we noticed. The search does not
  know about it, and nothing in the search was changed because of it. If it turns up in our list, it does not count as heard without a hint. One of the 40
  noise signals comes from these days too. We keep its name and its result hidden until our own list is saved. We have not looked at any other signal from these days.
- **28 December 2026, 10:30 UTC. Two repairs in how we count false alarms, before anything was searched.** We read our own program once more and found two weak spots. *The first:* chance pairs quieter than 8 were
  not kept, so everything below 8 looked rarer than it is, and our line for a maybe sits right there (on the 68 minutes around GW241110). Now they are kept from 7.5. *The second:* a loud merger that is heard in one detector also meets
  the shifted noise of the other one, up to 108 times. Our four days should hold two or three mergers, so the loudest one could hide the others. **What changes:** the loudest candidate is judged with everything left in.
  If it counts as a find, the second around it is taken out of the chance pairs, and then the next one is judged. PyCBC, one of LVK's searches, does the same. The list of candidates itself does not change: on the test recording it is
  the same to the last digit.
- **28 December 2026, 13:37 UTC. The search has run, and our list is empty.** 115 recordings, 3.93 days of listening with both detectors, and 425 days of shifted time to learn what noise can do. No find and no maybe. The loudest candidate reaches a
  clean loudness of 8.03 (21 June 2025, 02:40:17 UTC), and noise alone makes one like it every two and a half days. The 50 loudest candidates are in `results/search/our_list.csv`, as they came out. We save this list before we open any of LVK's. The
  200 hidden mergers are being searched for right now.
- **28 December 2026, 13:39 UTC. LVK heard nothing in those days either.** Our list was saved at 13:38 UTC, then we opened LVK's (`code/search/compare.py`, `results/search/comparison.json`). In the 3.93 days we searched, LVK has not published a single
  merger, and none of its half-heard signals there is more likely real than noise. (The one of our 82 that comes from these days, GW250619_203353, arrived while Hanford was off.) Two or three mergers would have been normal. Four days without any happen about
  one time in ten. So the two empty lists agree, but they cannot show that our search hears real mergers.
  **One more test, added now that we know this.** The same search, unchanged, runs over the recordings of our seven, 68 minutes each. Does it hear them without a hint? The false alarm rates come from the 425 days of shifted time above.
  We know where the seven are, so this only shows what the search can hear. It is no discovery. *What we know as we write this:* the first version of the search put GW241110 first in its 68 minutes. The other six have not been searched.
- **28 December 2026, 13:47 UTC. Both tests are done.** *The 200 hidden mergers* (`results/search/hidden_mergers.csv`): above a loudness of 10 we hear 98 of 110 (finds and maybes together), below it 35 of 90. Backwards pairs: 78 of 108, the others: 55 of 92.
  *The recordings of the seven* (`results/search/the_seven.json`): the search hears all seven, each as the loudest candidate in its 68 minutes, and nothing else there passes our lines. Five are finds, GW241110 (one false alarm in 15 days) and
  GW230723 (one in 5 days) are maybes. There is no find to measure, so this file is complete.
