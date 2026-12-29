"""E033: blind labels for the picked runs, from two models. Never reads the calls.

  SEQSNIFF_PMC=EXPORT label.py dossiers RUN_DIR      material per run: RUN_DIR/dossiers/<run>.md
  label.py ask RUN_DIR claude|gpt                    RUN_DIR/labels-<model>/<run>.json
  label.py compare RUN_DIR                           model_labels.tsv
"""

import concurrent.futures as cf
import json
import os
import subprocess
import sys
from collections import Counter
from pathlib import Path

import polars as pl

from seqsniff_cal.evidence import dossier, fulltext_paragraphs, key_sentences
from seqsniff_cal.reads import http_get

HERE = Path(__file__).parent
PROMPT = (HERE / "label_prompt.md").read_text()
CMD = {
    "claude": ["claude", "-p", "--model", "claude-opus-5-5", "--tools", ""],
    "gpt": ["pi", "-p", "--model", "openai-codex/gpt-6.1-sol", "--no-tools", "--no-session", "--no-extensions",
            "--no-skills", "--no-context-files"],
}
LABELS = {"rna", "dna", "amplicon", "both", "unclear"}
RUN_FIELDS = ["run_accession", "instrument_model", "library_layout", "nominal_length", "read_count", "base_count", "library_name",
              "library_construction_protocol", "experiment_title", "experiment_alias", "run_alias", "sample_alias",
              "sample_title", "sample_description", "scientific_name", "study_title"]


def material(study: str, run: str) -> str:
    url = ("https://www.ebi.ac.uk/ena/portal/api/filereport?result=read_run&format=json&accession="
           f"{study}&fields={','.join(RUN_FIELDS)}")
    runs = json.loads(http_get(url))
    me = next(r for r in runs if r["run_accession"] == run)
    groups = Counter((r["instrument_model"], r["library_layout"], r["scientific_name"]) for r in runs)
    alias = sorted({r["sample_alias"] or r["sample_title"] for r in runs})
    step = max(1, len(alias) // 25)
    d = dossier(study)
    papers = d[d.index("## PMC OA"):] if "## PMC OA" in d else d[d.index("## Papers"):]  # drops the archive-label table
    return "\n".join([
        f"# Run {run} of {study}", "", *(f"- {k}: {me[k]}" for k in RUN_FIELDS if me.get(k)), "",
        f"The study has {len(runs)} runs:", *(f"- {' | '.join(k)}: {n}" for k, n in groups.most_common(12)),
        f"Sample names, a spread: {', '.join(alias[::step][:30])}", "", papers])


def top_up(study: str, text: str) -> str:
    """dossier() quotes Methods only from papers with a deposit-style sentence. Where that left under
    12 sentences, add keyword sentences from every paper naming the accession."""
    if text.count("\n- *") >= 12 or "## More from" in text:
        return text
    pmc = Path(os.environ["SEQSNIFF_PMC"])
    ids = pl.read_parquet(pmc / "mentions.parquet").filter(pl.col("accession") == study)["pmcid"].unique().sort()
    ps = pl.read_parquet(pmc / "passages.parquet").sort("passage_index")
    for i in ids:
        x = ps.filter((pl.col("pmcid") == i) & pl.col("section_type").is_in(["METHODS", "RESULTS", "ABSTRACT"]))
        paras = list(x.select("section_type", "text").iter_rows())
        if "METHODS" not in x["section_type"]:
            paras = fulltext_paragraphs(i) or paras
        text += f"\n## More from {i}\n\n" + "\n".join(f"- *{t}*: {q}" for t, q in key_sentences(paras, limit=60)) + "\n"
    return text


def norm(s: str) -> str:
    return " ".join(s.split()).lower()


def ask(d: Path, model: str, run: str) -> str:
    out = d / f"labels-{model}" / f"{run}.json"
    if out.exists():
        return f"{run}: exists"
    text = (d / "dossiers" / f"{run}.md").read_text()[:120000]
    for _ in range(3):
        r = subprocess.run(CMD[model], input=f"{PROMPT}\n\n--- MATERIAL ---\n{text}", capture_output=True, text=True, timeout=900, cwd="/")
        try:
            j = json.loads(r.stdout[r.stdout.find("{"): r.stdout.rfind("}") + 1])
        except json.JSONDecodeError:
            continue
        if j.get("label") in LABELS:
            j["quote_ok"] = j["label"] == "unclear" or (bool(j.get("quote")) and norm(j["quote"]) in norm(text))
            out.write_text(json.dumps(j, indent=1) + "\n")
            return f"{run}: ok"
    return f"{run}: FAILED {r.stdout[:150]!r} {r.stderr[-300:]!r}"


if __name__ == "__main__":
    mode, d = sys.argv[1], Path(sys.argv[2])
    picks = pl.read_csv(HERE / "picked.tsv", separator="\t").rows()
    if mode == "dossiers":
        (d / "dossiers").mkdir(exist_ok=True)

        def one(p: tuple[str, str]) -> str:
            out = d / "dossiers" / f"{p[1]}.md"
            if not out.exists():
                out.write_text(material(*p))
            out.write_text(top_up(p[0], out.read_text()))
            return f"{p[1]}: {out.stat().st_size}"

        with cf.ThreadPoolExecutor(3) as ex:
            for f in [ex.submit(one, p) for p in picks]:
                try:
                    print(f.result(), flush=True)
                except Exception as e:  # noqa: BLE001 - rerun picks up what failed
                    print("FAILED", repr(e)[:200], flush=True)
    elif mode == "ask":
        (d / f"labels-{sys.argv[3]}").mkdir(exist_ok=True)
        with cf.ThreadPoolExecutor(6) as ex:
            for m in ex.map(lambda p: ask(d, sys.argv[3], p[1]), picks):
                print(m, flush=True)
    else:
        rows = []
        for study, run in picks:
            row = {"study_accession": study, "run_accession": run}
            for m in CMD:
                j = json.loads((d / f"labels-{m}" / f"{run}.json").read_text())
                row |= {f"{m}_{k}": j.get(k) for k in ("label", "quote_ok", "confidence", "doi", "quote", "reason")}
            rows.append(row)
        t = pl.DataFrame(rows, infer_schema_length=None)
        t.write_csv(HERE / "model_labels.tsv", separator="\t")
        print(t.group_by("claude_label", "gpt_label").len().sort("len", descending=True))
        print("bad quotes:", t.filter(~pl.col("claude_quote_ok") | ~pl.col("gpt_quote_ok")).height)
