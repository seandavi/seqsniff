"""The shipped ordered rule with three changes to its RNA steps (report.md).

1. LSU step: 2% LSU rRNA reads no longer means RNA when the SSU reads are genes: at least
   MIN_FLANK_READS reads run past a mature SSU end into flanking sequence, and they are at
   least `min_flank_share` of the flank reads that DNA would give (`dna_flank_reads`).
   Other RNA evidence (2, 3) overrides that.
2. Small-RNA step: `srna_frac` also counts eukaryotic and archaeal small RNAs
   (`euk_srna_frac`). Threshold as shipped.
3. New last step before shotgun: `hexamer_score >= min_hexamer_score` is a random-primed
   cDNA library.

Everything else is decide.py, same order, thresholds from thresholds.toml.
"""
import tomllib
from pathlib import Path

T = tomllib.loads((Path(__file__).resolve().parent.parent / "shared" / "thresholds.toml").read_text())
RNA = "metatranscriptome"

# Fixed, not fitted.
MIN_FLANK_READS = 3  # fewer flank reads decide nothing: one or two can be chimeras or pre-rRNA
HEXAMER_MARGIN = 1.25  # min_hexamer_score sits this far above the highest DNA score known
HEXAMER_PUBLIC_DNA_MAX = 0.24  # highest of 40 public Nextera and enzymatic WGS runs (not dev)


def num(r, k, default=0.0):
    v = r.get(k)
    return default if v is None or v == "" else float(v)


def dna_flank_reads(r):
    """Flank reads expected if every SSU read came from a gene in DNA. A read of L bases is
    a flank read if it holds a 21-mer at the gene's end and 20 bases past it: L - 40 start
    positions per end, of about 1462 + L at which a read is an SSU read. Geometry, not fitted;
    DNA studies in dev average 0.7-1.4 of this."""
    length = min(num(r, "insert_len_median"), 300)
    ssu_reads = round(num(r, "rrna_ssu_frac") * num(r, "informative_reads"))
    return ssu_reads * 2 * max(0.0, length - 40) / (1462 + length)


def flank_share(r):
    return num(r, "ssu_flank_reads") / max(dna_flank_reads(r), 1e-9)


def decide(r, min_flank_share, min_hexamer_score):
    li, am, mx, rna = T["low_info"], T["amplicon"], T["mixed"], T["metatranscriptome"]
    count = r.get("archive_read_count")
    if count is not None and count != "" and int(count) < li["min_reads"]:
        return "low-info"
    if num(r, "reads_sampled") < li["min_sampled"]:
        return "low-info"
    if num(r, "informative_frac", 1.0) < li["min_informative_frac"]:
        return "low-info"
    amp = num(r, "amplicon_read_frac")
    small_rna = num(r, "srna_frac") + num(r, "euk_srna_frac") >= rna["min_srna_frac"]
    hexamer = num(r, "hexamer_score") >= min_hexamer_score
    genes = num(r, "ssu_flank_reads") >= MIN_FLANK_READS and flank_share(r) >= min_flank_share
    if num(r, "rrna_lsu_frac") >= rna["min_lsu_frac"] and (not genes or small_rna or hexamer):
        return RNA
    if amp >= am["min_amplicon_frac"]:
        return "amplicon"
    mapped, plus = num(r, "rrna_mapped_reads"), num(r, "rrna_plus_frac", -1)
    if mapped >= rna["min_mapped_reads"] and abs(plus - 0.5) * 2 >= 1 - rna["max_strand_balance"]:
        return RNA
    if amp >= mx["min_amplicon_frac"]:
        return "mixed"
    if small_rna or hexamer:
        return RNA
    return "shotgun"


def fit(rows):
    off = float("inf")
    # min_hexamer_score: above every public DNA run and every training run that isn't RNA
    # and could reach the last step (shotgun when every run with enough flank reads is vetoed).
    dna = [num(r, "hexamer_score") for r in rows if r["assay"] != RNA and decide(r, 0.0, off) == "shotgun"]
    min_hex = HEXAMER_MARGIN * max(dna + [HEXAMER_PUBLIC_DNA_MAX])
    # min_flank_share: among training runs that are RNA by the LSU step alone and have
    # enough flank reads to judge, the cut with the fewest wrong calls; candidates are the
    # geometric midpoints between neighboring values, ties go to the widest gap.
    at_lsu = sorted(
        (flank_share(r), r["assay"] == RNA) for r in rows
        if num(r, "ssu_flank_reads") >= MIN_FLANK_READS
        and decide(r, off, min_hex) == RNA and decide(r | {"rrna_lsu_frac": 0}, off, min_hex) != RNA
    )
    cuts = [
        (sum((x >= (a * b) ** 0.5) == is_rna for x, is_rna in at_lsu), a / b, (a * b) ** 0.5)
        for (a, _), (b, _) in zip(at_lsu, at_lsu[1:]) if a < b
    ]
    min_flank = min(cuts)[2] if cuts else off
    return lambda r: decide(r, min_flank, min_hex)
