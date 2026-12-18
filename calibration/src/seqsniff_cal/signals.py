"""Signal functions: features computed from a list of reads.

v0 reproduces calibration/prototype/probe_v0.py exactly (read-start diversity and
primer hits in the first 40 bases); later signals are added alongside.
"""

from __future__ import annotations

import math
import re
import statistics
from collections import Counter

from .reads import Read

# Primer name -> regex with IUPAC degeneracy expanded (forward orientation as sequenced).
PRIMERS_V0 = {
    "515F": "GTG[CT]CAGC[AC]GCCGCGGTAA",
    "806R": "GGACTAC[ACGT][ACG]GGGT[AT]TCTAAT",
    "341F": "CCTACGGG[ACGT]GGC[AT]GCAG",
    "785R": "GACTAC[ACT][ACG]GGGTATCTAATCC",
    "27F": "AGAGTTTGAT[AC][CT]TGGCTCAG",
    "338R": "GCTGCCTCCCGTAGGAGT",
    "926R": "CCGTCAATTC[AC]TTT[AG]AGT",
}
_PRIMER_RE = {k: re.compile(v) for k, v in PRIMERS_V0.items()}


def v0_features(reads: list[Read]) -> dict[str, float | int]:
    """Read-start diversity and primer-at-start fractions (the 2026-12-10 probe)."""
    n = len(reads)
    if n == 0:
        return {"reads_sampled": 0}
    seqs = [r.seq for r in reads]
    pre = Counter(s[:20] for s in seqs)
    lens = sorted(len(s) for s in seqs)
    out: dict[str, float | int] = {
        "reads_sampled": n,
        "read_len_median": lens[n // 2],  # upper median, as in the prototype
        "top10_prefix_frac": round(sum(c for _, c in pre.most_common(10)) / n, 3),
        "uniq20_frac": round(len(pre) / n, 3),
    }
    for k, p in _PRIMER_RE.items():
        out[f"primer_{k}"] = round(sum(1 for s in seqs if p.search(s[:40])) / n, 3)
    return out


# --- v1 signals --------------------------------------------------------------------------

IUPAC = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "R": "[AG]",
    "Y": "[CT]",
    "S": "[CG]",
    "W": "[AT]",
    "K": "[GT]",
    "M": "[AC]",
    "B": "[CGT]",
    "D": "[AGT]",
    "H": "[ACT]",
    "V": "[ACG]",
    "N": "[ACGT]",
}

# name -> (IUPAC sequence 5'->3' as synthesized, target, gene position label).
# Sources: Caporaso 2011 / Parada 2016 / Apprill 2015 (515F/806R), Klindworth 2013
# (341F/785R), Lane 1991 (27F/338R/534R/1492R), Gardes & Bruns 1993 and White 1990
# (ITS1F/ITS2/ITS3/ITS4), Ihrmark 2012 (fITS7), Stoeck 2010 (TAReuk), Amaral-Zettler 2009 (V9).
PRIMERS = {
    "27F": ("AGAGTTTGATYMTGGCTCAG", "16S", "V1"),
    "338R": ("GCTGCCTCCCGTAGGAGT", "16S", "V2"),
    "534R": ("ATTACCGCGGCTGCTGG", "16S", "V3"),
    "341F": ("CCTACGGGNGGCWGCAG", "16S", "V3"),
    "357F": ("CCTACGGGAGGCAGCAG", "16S", "V3"),
    "515F": ("GTGYCAGCMGCCGCGGTAA", "16S", "V4"),
    "785R": ("GACTACHVGGGTATCTAATCC", "16S", "V4"),
    "806R": ("GGACTACNVGGGTWTCTAAT", "16S", "V4"),
    "926R": ("CCGTCAATTCMTTTRAGT", "16S", "V5"),
    "1391R": ("GACGGGCGGTGTGTRCA", "16S", "V9"),
    "1492R": ("GGTTACCTTGTTACGACTT", "16S", "end"),
    "ITS1F": ("CTTGGTCATTTAGAGGAAGTAA", "ITS", "ITS1"),
    "ITS1": ("TCCGTAGGTGAACCTGCGG", "ITS", "ITS1"),
    "ITS2": ("GCTGCGTTCTTCATCGATGC", "ITS", "ITS1"),
    "ITS3": ("GCATCGATGAAGAACGCAGC", "ITS", "ITS2"),
    "fITS7": ("GTGARTCATCGAATCTTTG", "ITS", "ITS2"),
    "ITS4": ("TCCTCCGCTTATTGATATGC", "ITS", "ITS2"),
    "TAReukF": ("CCAGCASCYGCGGTAATTCC", "18S", "V4"),
    "TAReukR": ("ACTTTCGTTCTTGATYRA", "18S", "V4"),
    "1391F": ("GTACACACCGCCCGTC", "18S", "V9"),
    "EukBr": ("TGATCCTTCTGCAGGTTCACCTAC", "18S", "V9"),
}
_PRIMER_V1 = {k: re.compile("".join(IUPAC[c] for c in v[0])) for k, v in PRIMERS.items()}
PRIMER_WINDOW = 70  # bases searched at the read start (454/Ion keys, barcodes, spacers)

# Adapter cores searched anywhere in the read. TruSeq omits the leading A: the read-through
# after an A-tailed insert begins GATCGGAAGAGC.
ADAPTERS = {"nextera": "CTGTCTCTTATACACATCT", "truseq": "GATCGGAAGAGC"}


def _kmers(s: str, k: int):
    return (s[i : i + k] for i in range(len(s) - k + 1))


def primer_hits(reads: list[Read], window: int = PRIMER_WINDOW) -> dict[str, list[int]]:
    """Per primer: the start offset of the first match in each read (-1 if none)."""
    out = {}
    for name, rx in _PRIMER_V1.items():
        offs = []
        for r in reads:
            m = rx.search(r.seq, 0, window)
            offs.append(m.start() if m else -1)
        out[name] = offs
    return out


def v1_features(reads: list[Read]) -> dict[str, float | int | str]:
    """Run-level features; see calibration/README.md for definitions."""
    n = len(reads)
    if n == 0:
        return {"reads_sampled": 0}
    seqs = [r.seq.upper() for r in reads]
    f: dict[str, float | int | str] = {"reads_sampled": n}
    lens = sorted(len(s) for s in seqs)
    f["read_len_median"] = lens[n // 2]
    f["read_len_cv"] = round(statistics.pstdev(lens) / max(1, statistics.mean(lens)), 3)

    # Read-start diversity (v0).
    pre = Counter(s[:20] for s in seqs)
    f["top10_prefix_frac"] = round(sum(c for _, c in pre.most_common(10)) / n, 3)
    f["uniq20_frac"] = round(len(pre) / n, 3)

    # Primers anywhere in the first PRIMER_WINDOW bases: best primer, its fraction, and
    # the share of reads that start with any known primer (the amplicon read fraction).
    hits = primer_hits(reads)
    fr = {k: sum(o >= 0 for o in v) / n for k, v in hits.items()}
    best = max(fr, key=lambda k: fr[k])
    f["primer_best"] = best if fr[best] > 0 else ""
    f["primer_best_frac"] = round(fr[best], 3)
    offs = [o for o in hits[best] if o >= 0]
    f["primer_best_offset"] = statistics.median(offs) if offs else -1
    any_hit = [any(hits[k][i] >= 0 for k in hits) for i in range(n)]
    f["primer_any_frac"] = round(sum(any_hit) / n, 3)
    for tgt in ("16S", "ITS", "18S"):
        f[f"primer_{tgt}_frac"] = round(
            sum(any(hits[k][i] >= 0 for k in hits if PRIMERS[k][1] == tgt) for i in range(n)) / n, 3
        )

    # Primer-free anchor: the most common 12-mer in read starts, counted once per read.
    anchor: Counter[str] = Counter()
    for s in seqs:
        anchor.update(set(_kmers(s[:PRIMER_WINDOW], 12)))
    a_kmer, a_cnt = anchor.most_common(1)[0] if anchor else ("", 0)
    f["anchor_frac"] = round(a_cnt / n, 3)
    f["anchor_kmer"] = a_kmer

    # Whole-read redundancy: exact duplicates, then 21-mer reuse across distinct reads.
    uniq = set(seqs)
    f["dup_read_frac"] = round(1 - len(uniq) / n, 3)
    km: Counter[str] = Counter()
    for s in uniq:
        km.update(set(_kmers(s, 21)))
    tot = sum(km.values())
    f["kmer_shared_frac"] = round(sum(c for c in km.values() if c > 1) / tot, 3) if tot else 0.0

    # Adapters: reads containing an adapter, and those where it starts in the first 10 bases
    # (adapter dimers: no insert).
    ad_pos = []
    for s in seqs:
        p = min((i for a in ADAPTERS.values() if (i := s.find(a[:12])) >= 0), default=-1)
        ad_pos.append(p)
    f["adapter_frac"] = round(sum(p >= 0 for p in ad_pos) / n, 3)
    f["dimer_frac"] = round(sum(0 <= p < 10 for p in ad_pos) / n, 3)

    # Low information: poly-G (two-color no-signal), N bases, low complexity.
    f["polyg_frac"] = round(sum("G" * 20 in s for s in seqs) / n, 3)
    tot_b = sum(lens)
    f["n_base_frac"] = round(sum(s.count("N") for s in seqs) / max(1, tot_b), 4)
    f["low_complexity_frac"] = round(sum(_low_complexity(s) for s in seqs) / n, 3)

    # Base composition and per-cycle entropy over the first 30 cycles.
    gc = [(s.count("G") + s.count("C")) / max(1, len(s)) for s in seqs]
    f["gc_mean"] = round(statistics.mean(gc), 3)
    f["gc_sd"] = round(statistics.pstdev(gc), 3)
    ent = []
    for i in range(30):
        col = Counter(s[i] for s in seqs if len(s) > i)
        t = sum(col.values())
        ent.append(-sum(c / t * math.log2(c / t) for c in col.values()) if t else 0.0)
    f["start_entropy"] = round(statistics.mean(ent), 3)

    # Quality alphabet: binned (NovaSeq ~4 values) vs full-range qualities.
    f["qual_alphabet"] = len(set("".join(r.qual for r in reads[:500])))
    return f


def _low_complexity(s: str, k: int = 3) -> bool:
    """True if fewer than 20% of the read's trinucleotides are distinct (DUST-like)."""
    ks = list(_kmers(s, k))
    return bool(ks) and len(set(ks)) < 0.2 * min(len(ks), 64)
