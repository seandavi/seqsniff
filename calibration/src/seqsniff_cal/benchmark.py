"""Build the labeled benchmark from per-study rules, and probe its runs.

benchmark/rules.tsv: one row per (study, subset) with the true assay and its evidence.
  study     ENA study accession
  match     run filter: `field~regex` terms joined by `;` (all must match), or `*`
  assay     shotgun | metatranscriptome | amplicon | mixed | low-info
  target    amplicon target/region (e.g. `16S V4`), else empty
  max_runs  how many matching runs to sample (seeded)
  split     train | heldout
  evidence  `doi:<doi>` and a verbatim quote, or `inspection:` notes
  quote     verbatim sentence from the paper (checked against benchmark/evidence/)
  verified  who checked it, and when

`build` expands rules to runs (benchmark/labels.tsv); `probe` adds features
(benchmark/features.tsv), resuming where it stopped.
"""

from __future__ import annotations

import argparse
import re
import zlib
from pathlib import Path

import polars as pl

from .reads import ena_filereport

NEAR_EMPTY = 1000  # runs with fewer reads than this in the archive are low-info
ASSAYS = {"shotgun", "metatranscriptome", "amplicon", "mixed", "low-info"}
BENCH = Path(__file__).resolve().parents[3] / "benchmark"


def _matches(run: dict[str, str], match: str) -> bool:
    if match.strip() == "*":
        return True
    for term in match.split(";"):
        field, _, pat = term.partition("~")
        if not re.search(pat, run.get(field.strip(), "") or ""):
            return False
    return True


def _norm(s: str) -> str:
    return " ".join(s.replace(" ", " ").split()).lower()


def check_rules(rules: pl.DataFrame, evidence_dir: Path) -> list[str]:
    """Problems with the rules: unknown assays, and quotes not found verbatim in the dossier."""
    problems = []
    for r in rules.iter_rows(named=True):
        if r["assay"] not in ASSAYS:
            problems.append(f"{r['study']}: unknown assay {r['assay']!r}")
        q = (r["quote"] or "").strip()
        dossier = evidence_dir / f"{r['study']}.md"
        if q and (not dossier.exists() or _norm(q) not in _norm(dossier.read_text())):
            problems.append(f"{r['study']}: quote not found in {dossier.name}: {q[:60]}...")
        if not q and not (r["evidence"] or "").startswith("inspection:"):
            problems.append(f"{r['study']}: no quote and no inspection note")
    return problems


def build(rules_path: Path, out: Path, evidence_dir: Path) -> pl.DataFrame:
    rules = pl.read_csv(rules_path, separator="\t", infer_schema_length=None)
    if problems := check_rules(rules, evidence_dir):
        raise SystemExit("rules.tsv problems:\n  " + "\n  ".join(problems))
    cache: dict[str, list[dict[str, str]]] = {}
    rows: list[dict] = []
    taken: set[str] = set()
    for i, r in enumerate(rules.iter_rows(named=True)):
        runs = cache.setdefault(r["study"], ena_filereport(r["study"]))
        hits = [x for x in runs if _matches(x, r["match"]) and x["fastq_ftp"]]
        # Seeded, order-independent sample: sort by a hash of the accession.
        hits.sort(key=lambda x: zlib.crc32(x["run_accession"].encode()))
        hits = [x for x in hits if x["run_accession"] not in taken][: int(r["max_runs"])]
        if not hits:
            raise SystemExit(f"rule {i} ({r['study']} {r['match']}) matches no runs")
        for x in hits:
            taken.add(x["run_accession"])
            rows.append(
                {
                    "run_accession": x["run_accession"],
                    "study_accession": r["study"],
                    "assay": r["assay"],
                    "target": r["target"] or "",
                    "split": r["split"],
                    "rule": i,
                    "evidence": r["evidence"],
                    "verified": r["verified"],
                    **{
                        f"ena_{k}": x[k]
                        for k in (
                            "library_strategy",
                            "library_selection",
                            "library_source",
                            "instrument_platform",
                            "instrument_model",
                            "library_layout",
                            "scientific_name",
                            "sample_alias",
                            "read_count",
                            "base_count",
                            "fastq_ftp",
                        )
                    },
                }
            )
    # Near-empty runs are low-info whatever was attempted (definition in benchmark/README.md);
    # the Methods assay is kept in `methods_assay`.
    for r in rows:
        r["methods_assay"] = r["assay"]
        rc = int(r["ena_read_count"] or 0)
        if rc < NEAR_EMPTY and r["assay"] != "low-info":
            r["assay"], r["target"] = "low-info", ""
            r["evidence"] = (
                f"near-empty: {rc} reads in the archive (< {NEAR_EMPTY}); " + r["evidence"]
            )
    df = pl.DataFrame(rows)
    df.write_csv(out, separator="\t")
    return df


def probe(labels: Path, out: Path, source: str, workers: int) -> pl.DataFrame:
    """Features for every labeled run. Features already in `out` are reused (label columns
    always come fresh from `labels`); failed or missing runs are probed."""
    from .cli import probe_many

    lab = pl.read_csv(labels, separator="\t", infer_schema_length=None)
    feats = pl.DataFrame()
    if out.exists():
        old = pl.read_csv(out, separator="\t", infer_schema_length=None)
        if "probe_error" in old.columns:
            old = old.filter(pl.col("probe_error").is_null())
        keep = ["run_accession"] + [c for c in old.columns if c not in lab.columns]
        feats = old.select(keep)
    have = set(feats["run_accession"]) if feats.height else set()
    todo = lab.filter(~pl.col("run_accession").is_in(list(have)))
    metas = [
        {"run_accession": r["run_accession"], "fastq_ftp": r["ena_fastq_ftp"]}
        for r in todo.iter_rows(named=True)
    ]
    if metas:
        new = pl.DataFrame(
            probe_many(metas, source=source, workers=workers), infer_schema_length=None
        )
        new = new.drop([c for c in ("fastq_ftp",) if c in new.columns])
        feats = pl.concat([feats, new], how="diagonal_relaxed") if feats.height else new
    df = lab.join(feats, on="run_accession", how="left")
    df.write_csv(out, separator="\t")
    return df


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="seqsniff-cal-benchmark")
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build", help="expand rules.tsv into labels.tsv")
    b.add_argument("--rules", type=Path, default=BENCH / "rules.tsv")
    b.add_argument("--out", type=Path, default=BENCH / "labels.tsv")
    b.add_argument("--evidence", type=Path, default=BENCH / "evidence")
    c = sub.add_parser("check", help="validate rules.tsv without network access")
    c.add_argument("--rules", type=Path, default=BENCH / "rules.tsv")
    c.add_argument("--evidence", type=Path, default=BENCH / "evidence")
    pr = sub.add_parser("probe", help="features for labels.tsv runs (resumable)")
    pr.add_argument("--labels", type=Path, default=BENCH / "labels.tsv")
    pr.add_argument("--out", type=Path, default=BENCH / "features.tsv")
    pr.add_argument("--source", choices=["ena", "sra"], default="sra")
    pr.add_argument("-j", "--workers", type=int, default=4)
    a = ap.parse_args(argv)
    if a.cmd == "probe":
        df = probe(a.labels, a.out, a.source, a.workers)
        err = (
            df.filter(pl.col("probe_error").is_not_null()).height
            if "probe_error" in df.columns
            else 0
        )
        print(f"{df.height} runs, {err} errors")
        return
    if a.cmd == "check":
        rules = pl.read_csv(a.rules, separator="\t", infer_schema_length=None)
        problems = check_rules(rules, a.evidence)
        print("\n".join(problems) or f"{rules.height} rules OK")
        raise SystemExit(1 if problems else 0)
    df = build(a.rules, a.out, a.evidence)
    print(df.group_by("split", "assay").len().sort("split", "assay"))


if __name__ == "__main__":
    main()
