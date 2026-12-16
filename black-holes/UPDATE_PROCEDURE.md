# Daily update procedure

The daily job follows these steps. A human can follow them too.

## 1. Re-check every existing entry
For each entry in `data/tracker.json`:
- Look for news since the last update: a new arXiv version, a journal acceptance, a reply or retraction thread from the author, a follow-up paper citing it, a Skydex review, or a TNS classification for TDE candidates.
- Move `ladder` only on evidence. Rules:
  - **Up a rung** only when the "next_test" (or an equivalent test) has been passed by someone, with a link.
  - **Down / Retracted** when the author withdraws it or a published test explains it away.
  - Never move a claim up because it got more likes or press.
- Update `next_test` to the next decisive test, and add the evidence link to `summary` or `url2`.

## 2. Look for new entries
Sources to sweep: arXiv astro-ph (black hole, dormant, Gaia DR4, TDE, IMBH, gravitational wave), Skydex Compact Objects, X posts from AI astronomy hunters (agent swarms, Claude, autonomous search), ESA / NASA / LIGO / EHT news, The Astronomer's Telegram and TNS for TDEs.
Add an entry when it is about black holes and is either a new claim, a new method, or a test of an old claim. Include AI and non-AI work; set `ai_used` honestly (`LLM / agent swarm`, `Classic ML`, `No AI`, `Not stated`).

## 3. Rules for entries
- Every entry needs a working source link. Mark anything unverified as such ("not verified", "approx.").
- IDs are permanent (`BH-0NN`, next free number). Never reuse an ID; retracted entries stay.
- No private information; only public posts and papers.

## 4. Rebuild and log
```
python black-holes/scripts/build.py
```
Add a dated section to `CHANGELOG.md` listing new entries and every ladder move (`BH-003: 2 Candidate → Retracted, because …`). If nothing changed, write "No changes" so the day is still logged.
