"""Quotes in seqsniff's and ENA's tables are plain text: they must not break or merge rows."""

import importlib.util
import urllib.request
from io import BytesIO
from pathlib import Path

import polars as pl

spec = importlib.util.spec_from_file_location(
    "corpus_run", Path(__file__).parents[1] / "scripts/corpus_run.py"
)
assert spec and spec.loader
corpus_run = importlib.util.module_from_spec(spec)
spec.loader.exec_module(corpus_run)

ERROR = 'not gzip: "<!DOCTYPE HTML PUBLIC \\"-//W3C//DTD HTML "'


def test_collect_keeps_rows_with_quotes(tmp_path: Path) -> None:
    for d in ("chunks", "retry", "slices"):
        (tmp_path / d).mkdir()
    (tmp_path / "chunks/00000.tsv").write_text(
        "run_accession\terror\nR1\t\nR2\titem not found\nR3\titem not found\n"
    )
    retried = f'run_accession\terror\nR2\t{ERROR}\nR3\t"open\n'
    (tmp_path / "retry/00000.tsv").write_text(retried)
    (tmp_path / "slices/retry-00000.tsv").write_text(retried)
    corpus_run.collect(tmp_path)
    want = {"R2": ERROR, "R3": '"open'}
    got = pl.read_parquet(tmp_path / "verdicts.parquet")
    assert got.height == 3
    for d in (
        got.filter(pl.col("run_accession") != "R1"),
        pl.read_parquet(tmp_path / "slices.parquet"),
    ):
        assert dict(d.select("run_accession", "error").rows()) == want


def test_retry_metadata_keeps_quotes(tmp_path: Path, monkeypatch) -> None:
    rows = [
        {c: "" for c in corpus_run.ENA_FIELDS}
        | {"run_accession": r, "sample_alias": a, "fastq_ftp": "x"}
        for r, a in (("R1", '"open'), ("R2", 'a "b" c'), ("R3", "plain"))
    ]
    lines = ["\t".join(corpus_run.ENA_FIELDS)] + ["\t".join(r.values()) for r in rows]
    monkeypatch.setattr(
        urllib.request, "urlopen", lambda *a, **k: BytesIO("\n".join(lines).encode())
    )
    monkeypatch.setattr(corpus_run.subprocess, "run", lambda *a, **k: None)
    (tmp_path / "chunks").mkdir()
    (tmp_path / "chunks/00000.tsv").write_text(
        "run_accession\terror\n" + "".join(f"R{i}\tgone\n" for i in (1, 2, 3))
    )
    corpus_run.retry(tmp_path, "seqsniff")
    assert (tmp_path / "retry/00000.meta.tsv").read_text().splitlines() == lines
