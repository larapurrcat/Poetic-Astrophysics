"""Rebuild BLACKHOLE_HUNTERS_RESEARCHERS_UPDATES.md and tracker.csv from data/tracker.json.

Run from the repo root:  python black-holes/scripts/build.py
"""
import csv
import json
from collections import Counter
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "tracker.json"
CSV = ROOT / "data" / "tracker.csv"
MD = ROOT / "BLACKHOLE_HUNTERS_RESEARCHERS_UPDATES.md"
NOTION_URL = "https://app.notion.com/p/43888ce6b33381b3a3faeb554cabfc37"

LADDER_ORDER = [
    "5 Accepted",
    "4 Independently confirmed",
    "3 Survived kill tests",
    "2 Candidate",
    "1 Signal",
    "Method test",
    "Theory / model",
    "Retracted",
]
LADDER_ICON = {
    "5 Accepted": "🟢",
    "4 Independently confirmed": "🔵",
    "3 Survived kill tests": "🟠",
    "2 Candidate": "🟡",
    "1 Signal": "⚪",
    "Method test": "🟤",
    "Theory / model": "🟣",
    "Retracted": "🔴",
}
FIELDS = ["id", "title", "summary", "who", "x_handle", "url", "url2", "object",
          "ai_used", "ai_setup", "posted", "ladder", "next_test", "lesson"]


def cell(text: str) -> str:
    return (text or "").replace("|", "\\|").replace("\n", " ")


def link(url: str, label: str) -> str:
    return f"[{label}]({url})" if url else ""


def main() -> None:
    rows = json.loads(DATA.read_text(encoding="utf-8"))

    with CSV.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in FIELDS})

    counts = Counter(r["ladder"] for r in rows)
    ai = Counter(r["ai_used"] for r in rows)
    out = [
        "# 🕳️ Blackhole Hunters/Researchers Updates",
        "",
        "> *Stars torn apart, wobbles around nothing, ripples in spacetime.*",
        "> A living map of black hole research, made by AI hunters and classic astronomers alike.",
        "",
        f"_Last rebuilt: {date.today().isoformat()} · {len(rows)} entries_",
        "",
        f"📓 **Notion version:** [Blackhole Hunters/Researchers Updates on Notion]({NOTION_URL}) (same entries, filterable by rung, object and AI use).",
        "",
        "## The confidence ladder",
        "",
        "Every claim climbs these rungs. AI makes rung 1 almost free; the real work is climbing, or knocking claims off.",
        "",
        "| Rung | Meaning |",
        "|---|---|",
        "| ⚪ 1 Signal | Something odd in the data, like a star wobbling around nothing visible. |",
        "| 🟡 2 Candidate | Survives basic checks and gets posted (X, Skydex, arXiv). |",
        "| 🟠 3 Survived kill tests | People tried to explain it away (two normal stars, stripped star, Gaia scanning-law alias, blends) and failed. |",
        "| 🔵 4 Independently confirmed | Someone else, ideally with different data, sees the same thing. |",
        "| 🟢 5 Accepted | Peer-reviewed and nobody has broken it. |",
        "| 🔴 Retracted | Fell off the ladder. Still worth keeping: failures teach the most. |",
        "| 🟤 Method test | Tests a workflow or tool, not a single object. |",
        "| 🟣 Theory / model | A prediction or model, not a detection. Sits beside the ladder until observations test it. |",
        "",
        "## At a glance",
        "",
        "**By rung:** " + " · ".join(f"{LADDER_ICON.get(k,'')} {k}: {counts[k]}" for k in LADDER_ORDER if counts[k]),
        "",
        "**By AI use:** " + " · ".join(f"{k}: {v}" for k, v in ai.most_common()),
        "",
    ]

    for rung in LADDER_ORDER:
        group = sorted((r for r in rows if r["ladder"] == rung), key=lambda r: r["posted"], reverse=True)
        if not group:
            continue
        out += [f"## {LADDER_ICON.get(rung,'')} {rung}", "",
                "| ID | Finding | Who | Object | AI | Posted | Next test | Links |",
                "|---|---|---|---|---|---|---|---|"]
        for r in group:
            who = r["who"] + (f" ({r['x_handle']})" if r["x_handle"].startswith("@") else "")
            links = " · ".join(x for x in [link(r["url"], "source"), link(r.get("url2", ""), "paper/more")] if x)
            out.append(
                f"| {r['id']} | **{cell(r['title'])}**<br>{cell(r['summary'])} | {cell(who)} | {cell(r['object'])} "
                f"| {cell(r['ai_used'])} | {cell(r['posted'])} | {cell(r['next_test'])} | {links} |"
            )
        out.append("")

    out += ["## Lessons for us", ""]
    for r in rows:
        out.append(f"- **{r['id']}** {cell(r['lesson'])}")
    out += ["", "---", "Data: [`data/tracker.json`](data/tracker.json) · [`data/tracker.csv`](data/tracker.csv) · Change history: [`CHANGELOG.md`](CHANGELOG.md)", ""]
    MD.write_text("\n".join(out), encoding="utf-8")
    print(f"Built {MD.name} and {CSV.name} from {len(rows)} entries")


if __name__ == "__main__":
    main()
