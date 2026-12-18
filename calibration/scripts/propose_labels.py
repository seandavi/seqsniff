"""Ask a headless Claude to propose benchmark rules for each study from its dossier.

Proposals are written to benchmark/proposals/<study>.json for a person to review;
quotes are checked verbatim later by `seqsniff-cal-benchmark check`.
Usage: uv run python scripts/propose_labels.py [STUDY ...]
"""

import concurrent.futures as cf
import json
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

from seqsniff_cal.reads import ena_filereport

HERE = Path(__file__).parent
BENCH = HERE.parent.parent / "benchmark"
PROMPT = (HERE / "label_prompt.md").read_text()
GROUP = (
    "library_strategy",
    "library_selection",
    "instrument_model",
    "scientific_name",
    "library_layout",
)


def groups_text(study: str) -> str:
    g: dict[tuple, list[str]] = defaultdict(list)
    for r in ena_filereport(study):
        g[tuple(r[k] for k in GROUP)].append(r["sample_alias"])
    out = ["ENA run groups (" + ", ".join(GROUP) + "): count, example sample_alias values"]
    for k, al in sorted(g.items(), key=lambda kv: -len(kv[1])):
        ex = sorted(set(al))
        ex = ex[:6] + ex[-4:] if len(ex) > 10 else ex
        out.append(f"- {' | '.join(k)}: {len(al)} runs; e.g. {', '.join(ex)}")
    return "\n".join(out)


def propose(study: str) -> str:
    out = BENCH / "proposals" / f"{study}.json"
    if out.exists():
        return f"{study}: exists"
    dossier = (BENCH / "evidence" / f"{study}.md").read_text()
    msg = f"{PROMPT}\n\n{groups_text(study)}\n\n--- DOSSIER ---\n{dossier[:120000]}"
    res = subprocess.run(
        ["claude", "-p", "--model", "claude-opus-5-5", "--tools", ""],
        input=msg,
        capture_output=True,
        text=True,
        timeout=900,
    )
    txt = res.stdout.strip()
    txt = txt[txt.find("{") : txt.rfind("}") + 1]
    try:
        json.loads(txt)
    except json.JSONDecodeError:
        return f"{study}: bad JSON: {res.stdout[:200]} {res.stderr[:200]}"
    out.parent.mkdir(exist_ok=True)
    out.write_text(txt + "\n")
    return f"{study}: ok"


if __name__ == "__main__":
    studies = sys.argv[1:] or [p.stem for p in sorted((BENCH / "evidence").glob("*.md"))]
    with cf.ThreadPoolExecutor(6) as ex:
        for r in ex.map(propose, studies):
            print(r, flush=True)
