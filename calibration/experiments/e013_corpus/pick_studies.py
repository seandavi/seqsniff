"""E013: pick the studies to label next, from the candidate set.

Labels come from a study's Methods, so labeling works per study, not per run. For each
stratum (see README) this takes the eligible studies in CRC32 order of the accession,
which is fixed and arbitrary, rather than the biggest studies or the ones seqsniff looks
right on. Eligible means:

- at least MIN_RUNS candidate runs in that stratum;
- at least one PMC Open Access paper that names the study (PMC_COUNTS, from cdsci-lake),
  so a dossier can carry Methods text;
- not already in the benchmark, and not picked for an earlier stratum.

A third of the picks are held out, again by CRC32, so the split is by study as in E005.
Usage (from calibration/):
  uv run python experiments/e013_corpus/pick_studies.py PMC_COUNTS.tsv
Writes picked_studies.tsv here.

A later batch: `--batch N` excludes every study in picked_studies*.tsv here, takes
the next studies in the same order, holds them all out (an evaluation set nobody has
seen errors from), and writes picked_studies_batchN.tsv. Batch 2 (2026-12-21) is the
clean held-out set #60 asks for, since E015's errors informed E016.
"""

import sys
import zlib
from pathlib import Path

import polars as pl

HERE = Path(__file__).parent
MIN_RUNS = 10
# (stratum, studies to pick). Weighted toward the questions the benchmark can't answer
# yet: unstranded/host RNA (#18, #47), non-metagenomic libraries (#47), label flags.
PLAN = [
    ("rna_label_called_dna", 6),
    ("dna_label_called_rna", 6),
    ("rna_label", 3),
    ("genomic_source", 5),
    ("label_flag", 6),
    ("partie_amplicon_seqsniff_wgs", 3),
    ("partie_wgs_seqsniff_amplicon", 2),
    ("partie_other", 2),
    ("mixed", 2),
    ("low_info", 2),
    ("lsu_borderline", 3),
    ("background_shotgun", 3),
]
# Platforms with no study in the benchmark: one study each, from any stratum.
PLATFORMS = ["ABI_SOLID", "OXFORD_NANOPORE", "DNBSEQ"]


def crc(s: str) -> int:
    return zlib.crc32(s.encode())


batch = int(sys.argv[sys.argv.index("--batch") + 1]) if "--batch" in sys.argv else 1
c = pl.read_csv(HERE / "candidates.tsv", separator="\t", infer_schema_length=0).with_columns(
    pl.col("stratum").str.split(";"))
pmc = pl.read_csv(sys.argv[1], separator="\t")
bench = set(pl.read_csv(HERE / "../../../benchmark/labels.tsv", separator="\t",
                        infer_schema_length=0)["study_accession"])
with_paper = set(pmc.filter(pl.col("papers") >= 1)["study_accession"])
runs = c.explode("stratum")

picked: dict[str, str] = {}
earlier: set[str] = set()
if batch > 1:
    for f in HERE.glob("picked_studies*.tsv"):
        earlier |= set(pl.read_csv(f, separator="\t")["study_accession"])


def eligible(df: pl.DataFrame) -> list[str]:
    n = df.group_by("study_accession").len().filter(pl.col("len") >= MIN_RUNS)["study_accession"].to_list()
    return sorted((s for s in n if s in with_paper and s not in bench and s not in picked and s not in earlier),
                  key=crc)


for stratum, k in PLAN:
    for s in eligible(runs.filter(pl.col("stratum") == stratum))[:k]:
        picked[s] = stratum
for platform in PLATFORMS:
    for s in eligible(c.filter(pl.col("instrument_platform") == platform))[:1]:
        picked[s] = f"platform:{platform}"

out = (pl.DataFrame({"study_accession": list(picked), "picked_for": list(picked.values())})
       .with_columns(h=pl.col("study_accession").map_elements(crc, return_dtype=pl.Int64))
       .join(pmc, on="study_accession", how="left")
       .join(c.group_by("study_accession").agg(candidate_runs=pl.len(),
                                               platforms=pl.col("instrument_platform").unique().sort().str.join(","),
                                               strategies=pl.col("library_strategy").unique().sort().str.join(","),
                                               verdicts=pl.col("verdict").unique().sort().str.join(",")),
             on="study_accession"))
# Hold out every third study in CRC32 order: a split by study, fixed before any labels exist.
out = (out.sort("h").with_row_index("i")
       .with_columns(split=pl.when((pl.col("i") % 3 == 0) | (batch > 1)).then(pl.lit("heldout")).otherwise(pl.lit("train")))
       .drop("i", "h").sort("picked_for", "study_accession"))
out.write_csv(HERE / ("picked_studies.tsv" if batch == 1 else f"picked_studies_batch{batch}.tsv"), separator="\t")
with pl.Config(tbl_rows=60, tbl_width_chars=200, fmt_str_lengths=40):
    print(out.select("study_accession", "picked_for", "split", "papers", "methods_mentions", "candidate_runs",
                     "platforms", "verdicts"))
print(out.group_by("split").len())
