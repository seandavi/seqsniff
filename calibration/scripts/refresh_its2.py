"""Bring a collected 0.3.1 survey to 0.3.2: rerun the only runs the ITS2 fix (#86) can change.

  refresh_its2.py OUTDIR SEQSNIFF_0.3.2_BIN      (after `corpus_run.py collect`; fastq-dump on PATH)

0.3.2 differs from 0.3.1 only where a sample has LSU reads at or above 2% and ITS primers at or above 20%.
Those runs are read again with 0.3.2 and replace their rows in verdicts.parquet. The 0.3.1 table is kept
as verdicts-0.3.1.parquet, and its2_refresh.tsv lists every rerun with both verdicts. slices.parquet is
unchanged: features don't depend on the rule.
"""

import subprocess
import sys
from pathlib import Path

import polars as pl

out, binary = Path(sys.argv[1]), sys.argv[2]
assert "0.3.2" in subprocess.run([binary, "--version"], capture_output=True, text=True).stdout
old_path = out / "verdicts-0.3.1.parquet"
if not old_path.exists():
    (out / "verdicts.parquet").rename(old_path)
old = pl.read_parquet(old_path)


def num(c: str) -> pl.Expr:
    return pl.col(c).cast(pl.Float64, strict=False)


ids = (pl.scan_parquet(out / "slices.parquet").filter((num("rrna_lsu_frac") >= 0.02) & (num("primer_ITS_frac") >= 0.2))
       .select("run_accession").unique().collect()["run_accession"])
new = []
for source, folder, jobs in (("sra", "chunks", "16"), ("ena", "retry", "4")):
    want = set(old.filter(pl.col("run_accession").is_in(ids.implode()) & (pl.col("source") == source))["run_accession"])
    if not want:
        continue
    metas = [pl.read_csv(p, separator="\t", infer_schema_length=0) for p in sorted((out / folder).glob("*.meta.tsv"))]
    m = pl.concat(metas, how="diagonal").filter(pl.col("run_accession").is_in(list(want))).unique("run_accession")
    assert m.height == len(want), f"{source}: metadata for {m.height} of {len(want)}"
    m.write_csv(out / f"its2_{source}.meta.tsv", separator="\t")
    res = out / f"its2_{source}.tsv"
    subprocess.run([binary, "--meta", str(out / f"its2_{source}.meta.tsv"), "--source", source, "-j", jobs, "-n", "3000",
                    "-o", str(res)], check=True)
    new.append(pl.read_csv(res, separator="\t", infer_schema_length=0).with_columns(source=pl.lit(source)))
if not new:
    old.write_parquet(out / "verdicts.parquet")
    print("no run to refresh")
    sys.exit()
n = pl.concat(new, how="diagonal")
failed = n.filter(pl.col("error").fill_null("") != "")
n = n.filter(pl.col("error").fill_null("") == "")
n = n.select([pl.col(c).cast(old.schema[c]) if c in n.columns else pl.lit(None, old.schema[c]).alias(c) for c in old.columns])
pl.concat([old.filter(~pl.col("run_accession").is_in(n["run_accession"].implode())), n]).write_parquet(out / "verdicts.parquet")
log = old.select("run_accession", "study_accession", "library_strategy", old_verdict="verdict").join(
    n.select("run_accession", new_verdict="verdict", target="target"), on="run_accession")
log.write_csv(out / "its2_refresh.tsv", separator="\t")
print(f"{n.height} runs read again, {log.filter(pl.col('old_verdict') != pl.col('new_verdict')).height} verdicts changed,"
      f" {failed.height} failed and keep 0.3.1's verdict")
if failed.height:
    failed.select("run_accession", "error").write_csv(out / "its2_failed.tsv", separator="\t")
    sys.exit("some runs failed: rerun this script")
