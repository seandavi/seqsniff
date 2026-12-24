"""E031: the shipped rule against the rule plus the priming step, on batch 5, once.

  run.py SEQSNIFF_BIN    (0.2.2 or later; from calibration/, SEQSNIFF_CACHE set)

Design and pass criteria are in README.md, fixed before the batch was picked. Results are given
by the stratum a study was picked for and by true class. Verdicts are at 3,000 reads, no re-sampling.
"""

import os
import random
import subprocess
import sys
import tempfile
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "e030_rna_panel"))
from from_counts import gc_delta_and_palindrome, hexamer_score  # noqa: E402

from seqsniff_cal.decide import decide, load_thresholds  # noqa: E402

GC, HEX = 0.03, 0.30
RNA = "metatranscriptome"
BENCH = HERE / "../../../benchmark"
T = load_thresholds()
lab = pl.read_csv(BENCH / "labels.tsv", separator="\t", infer_schema_length=None).filter(
    pl.col("verified").fill_null("").str.contains("E031 batch 5"))
pick = pl.read_csv(HERE / "picked_studies.tsv", separator="\t").select(study_accession="study", stratum="stratum")
lab = lab.join(pick, on="study_accession", how="left")
files = [f"{os.environ['SEQSNIFF_CACHE']}/{r}.sra1.3000.fq.gz" for r in lab["run_accession"]]
with tempfile.TemporaryDirectory() as tmp:
    subprocess.run([sys.argv[1], *files, "-j", "8", "--adaptive-reads", "0", "-o", f"{tmp}/o", "--slices", f"{tmp}/s"], check=True)
    s = pl.read_csv(f"{tmp}/s", separator="\t", infer_schema_length=0)
S = {Path(r["run_accession"]).name.split(".")[0]: r for r in s.iter_rows(named=True)}
rows = []
for r in lab.to_dicts():
    f = S[r["run_accession"]]
    v = str(decide(f, T, int(r["ena_read_count"]) if r["ena_read_count"] not in (None, "") else None)["verdict"])
    gc = gc_delta_and_palindrome(f["start_counts_distinct"])[0] if f["start_counts_distinct"] else 0.0
    hx = hexamer_score(f["start_counts"]) if f["start_counts"] else 0.0
    leader = float(f["anchor_frac"] or 0) >= 0.01 and 0 <= float(f["anchor_downstream_frac"] or -1) < 0.05
    primed = gc >= GC and hx >= HEX and not leader
    rows.append({"run_accession": r["run_accession"], "study_accession": r["study_accession"], "stratum": r["stratum"],
                 "assay": r["assay"], "platform": r["ena_instrument_platform"], "strategy": r["ena_library_strategy"],
                 "shipped": v, "with_priming": RNA if v == "shotgun" and primed else v,
                 "start_gc_delta": round(gc, 4), "hexamer_score": round(hx, 3), "leader": leader,
                 "rrna_lsu_frac": f["rrna_lsu_frac"], "srna_frac": f["srna_frac"], "read_len_median": f["read_len_median"]})
x = pl.DataFrame(rows).sort("stratum", "study_accession", "run_accession")
x.write_csv(HERE / "runs.tsv", separator="\t")


def line(name: str, d: pl.DataFrame) -> None:
    rna, other = d.filter(pl.col("assay") == RNA), d.filter(pl.col("assay") != RNA)
    print(f"{name}: {d.height} runs, {d['study_accession'].n_unique()} studies")
    for m in ("shipped", "with_priming"):
        fp = other.filter(pl.col(m) == RNA)
        print(f"  {m:13s} accuracy {(d[m] == d['assay']).mean():.3f}  RNA {(rna[m] == RNA).sum()}/{rna.height}"
              f"  false RNA {fp.height}/{other.height} in {fp['study_accession'].n_unique()} studies")


line("ALL", x)
line("without amplified DNA", x.filter(pl.col("stratum") != "amplified_dna"))
for k in sorted(x["stratum"].unique()):
    line(k, x.filter(pl.col("stratum") == k))
d = x.filter(pl.col("stratum") != "amplified_dna")
by = {k: g for (k,), g in d.group_by("study_accession")}
ids, rng, diff = sorted(by), random.Random(31), []
for _ in range(2000):
    g = pl.concat([by[rng.choice(ids)] for _ in ids])
    diff.append((g["with_priming"] == g["assay"]).mean() - (g["shipped"] == g["assay"]).mean())
diff.sort()
print(f"accuracy change without amplified DNA: 95% CI {diff[50]:+.3f} to {diff[1949]:+.3f} (resampling studies)")
with pl.Config(tbl_rows=80, tbl_width_chars=170):
    print("changed:", x.filter(pl.col("shipped") != pl.col("with_priming")).group_by("stratum", "study_accession", "assay").len().sort("stratum"))
    print("RNA still missed:", x.filter((pl.col("assay") == RNA) & (pl.col("with_priming") != RNA)).group_by("study_accession", "with_priming").agg(
        pl.len(), pl.col("start_gc_delta").median(), pl.col("hexamer_score").median()).sort("study_accession"))
