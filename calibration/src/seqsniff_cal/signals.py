"""Signal functions: features computed from a list of reads.

v0 reproduces calibration/prototype/probe_v0.py exactly (read-start diversity and
primer hits in the first 40 bases); later signals are added alongside.
"""

from __future__ import annotations

import math
import re
import statistics
from collections import Counter
from pathlib import Path

from .priming import priming_features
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

# Adapter cores searched anywhere in the read. TruSeq read-through is often missing its
# first bases (A-tailing, or the start of the read clipped), so two cores are used.
ADAPTERS = {
    "nextera": "CTGTCTCTTATAC",
    "truseq": "GATCGGAAGAGC",
    "truseq_mid": "GAGCACACGTCT",
}
_ADAPTER_RE = re.compile("|".join(ADAPTERS.values()))
ANCHOR_TAG_MIN = 0.01  # anchor_frac above which anchor-carrying reads count as amplicon reads
# The anchor tag only counts for runs whose median read length is in this band (E016):
# long reads (ONT, PacBio) start with platform adapters and barcodes, and in very short
# reads (SOLiD, cfDNA) a non-repeat 12-mer can sit in 10-20% of reads without any
# amplicon. Long-read amplicons are still caught by primers and the SSU sketch.
ANCHOR_READ_LEN = (60, 1000)
# A shared start is a primer only if the sequence after it stays shared (E023): in
# amplicons the 12-mer 20 bases past the anchor still recurs (>= 0.16 in the benchmark),
# while library leaders (ONT adapters/barcodes) are followed by random sequence (<= 0.005).
ANCHOR_DOWNSTREAM_GAP = 20
ANCHOR_DOWNSTREAM_MIN = 0.05
ANCHOR_DOWNSTREAM_MIN_READS = 10  # fewer anchor reads with room downstream: check not applied
MIN_INSERT = 30  # reads with a shorter insert before the adapter carry no information
DIMER_INSERT = 15


def _kmers(s: str, k: int):
    return (s[i : i + k] for i in range(len(s) - k + 1))


def adapter_position(seq: str) -> int:
    """Start of the first adapter core in `seq`, or -1."""
    m = _ADAPTER_RE.search(seq)
    if not m:
        return -1
    # A TruSeq mid-core hit sits 7 bases into the adapter (AGATCGGAAGAGCACACGTCT...).
    return max(0, m.start() - 7) if m.group() == ADAPTERS["truseq_mid"] else m.start()


def primer_hits(seqs: list[str], window: int = PRIMER_WINDOW) -> dict[str, list[int]]:
    """Per primer: the start offset of the first match in each read (-1 if none)."""
    out = {}
    for name, rx in _PRIMER_V1.items():
        offs = []
        for s in seqs:
            m = rx.search(s, 0, window)
            offs.append(m.start() if m else -1)
        out[name] = offs
    return out


REFERENCE_DIR = Path(__file__).resolve().parents[3] / "reference"
RRNA_PREFIX = 300  # long reads: the first 300 bases decide, as in E002
_RRNA_REFS: dict | None = None


def default_rrna_refs() -> dict:
    """{feature name: (sorted hashes, scale)} for the embedded SILVA sketches (E002)."""
    global _RRNA_REFS
    if _RRNA_REFS is None:
        from .rrna import load_reference

        files = {
            "rrna_ssu": "silva138.2_ssu_k21_s16_m5.u64",
            "rrna_lsu": "silva138.2_lsuonly_k21_s16_m5.u64",
        }
        _RRNA_REFS = {
            k: (load_reference(REFERENCE_DIR / v), 16)
            for k, v in files.items()
            if (REFERENCE_DIR / v).exists()
        }
    return _RRNA_REFS


_SRNA_REF: tuple | None = None


def default_srna_ref() -> tuple:
    """(sorted hashes, scale) for the embedded bacterial small-RNA sketch (E018), or ()."""
    global _SRNA_REF
    if _SRNA_REF is None:
        from .rrna import load_reference

        p = REFERENCE_DIR / "rfam15.2_srna_k21_s16.u64"
        _SRNA_REF = (load_reference(p), 16) if p.exists() else ()
    return _SRNA_REF


CONTROL_MIN_HITS = 5  # a read is a control read with at least this many exact 21-mer hits
_CONTROL_SETS: dict | None = None


def default_control_sets() -> dict:
    """{feature name: sorted canonical 21-mers} for PhiX174 and the synDNA spike-ins."""
    global _CONTROL_SETS
    if _CONTROL_SETS is None:
        from .rrna import load_reference

        files = {"phix": "phix174_k21.u64", "syndna": "syndna_k21_derived.u64"}
        _CONTROL_SETS = {
            k: load_reference(REFERENCE_DIR / v)
            for k, v in files.items()
            if (REFERENCE_DIR / v).exists()
        }
    return _CONTROL_SETS


def control_read_flags(seqs: list[str], kset) -> list[bool]:
    import numpy as np

    from .rrna import canonical_kmers

    out = []
    for s in seqs:
        km = canonical_kmers(s.encode())
        pos = np.searchsorted(kset, km)
        hit = (pos < len(kset)) & (kset[np.minimum(pos, len(kset) - 1)] == km)
        out.append(int(hit.sum()) >= CONTROL_MIN_HITS)
    return out


def v1_features(reads: list[Read], rrna_ref: dict | None = None) -> dict[str, float | int | str]:
    """Run-level features; see calibration/README.md for definitions.

    Reads are first trimmed at the first adapter core; reads whose insert is shorter
    than MIN_INSERT are counted (adapter_frac, dimer_frac, informative_frac) and then
    dropped, so short-insert libraries don't look like amplicons.
    """
    n = len(reads)
    if n == 0:
        return {"reads_sampled": 0, "informative_reads": 0}
    raw = [r.seq.upper() for r in reads]
    f: dict[str, float | int | str] = {"reads_sampled": n}
    raw_lens = sorted(len(s) for s in raw)
    f["read_len_median"] = raw_lens[n // 2]
    f["read_len_cv"] = round(statistics.pstdev(raw_lens) / max(1, statistics.mean(raw_lens)), 3)

    ad = [adapter_position(s) for s in raw]
    f["adapter_frac"] = round(sum(p >= 0 for p in ad) / n, 3)
    f["dimer_frac"] = round(sum(0 <= p < DIMER_INSERT for p in ad) / n, 3)
    seqs = [s[:p] if p >= 0 else s for s, p in zip(raw, ad, strict=True)]
    seqs = [s for s in seqs if len(s) >= MIN_INSERT]
    m = len(seqs)
    f["informative_reads"] = m
    f["informative_frac"] = round(m / n, 3)
    f["polyg_frac"] = round(sum("G" * 20 in s for s in raw) / n, 3)
    f["n_base_frac"] = round(sum(s.count("N") for s in raw) / max(1, sum(raw_lens)), 4)
    f["low_complexity_frac"] = round(sum(_low_complexity(s) for s in raw) / n, 3)
    f["qual_alphabet"] = len(set("".join(r.qual for r in reads[:500])))
    if m == 0:
        return f
    lens = sorted(len(s) for s in seqs)
    f["insert_len_median"] = lens[m // 2]
    f |= priming_features(seqs)

    # Read-start diversity (v0 definitions, on informative reads).
    pre = Counter(s[:20] for s in seqs)
    f["top10_prefix_frac"] = round(sum(c for _, c in pre.most_common(10)) / m, 3)
    f["uniq20_frac"] = round(len(pre) / m, 3)

    # Primers anywhere in the first PRIMER_WINDOW bases: best primer, its fraction, and
    # the share of reads that start with any known primer (the amplicon read fraction).
    hits = primer_hits(seqs)
    fr = {k: sum(o >= 0 for o in v) / m for k, v in hits.items()}
    best = max(fr, key=lambda k: fr[k])
    f["primer_best"] = best if fr[best] > 0 else ""
    f["primer_best_frac"] = round(fr[best], 3)
    offs = [o for o in hits[best] if o >= 0]
    f["primer_best_offset"] = statistics.median(offs) if offs else -1
    f["primer_any_frac"] = round(sum(any(hits[k][i] >= 0 for k in hits) for i in range(m)) / m, 3)
    for tgt in ("16S", "ITS", "18S"):
        names = [k for k in hits if PRIMERS[k][1] == tgt]
        f[f"primer_{tgt}_frac"] = round(
            sum(any(hits[k][i] >= 0 for k in names) for i in range(m)) / m, 3
        )

    # Primer-free anchor: the most common 12-mer in read starts, counted once per read.
    anchor: Counter[str] = Counter()
    for s in seqs:
        anchor.update({k for k in _kmers(s[:PRIMER_WINDOW], 12) if "N" not in k})
    # Highest count, ties to the smallest 12-mer (as in Rust). most_common() would break
    # ties by insertion order, which follows set iteration and so Python's per-process
    # hash seed: the anchor, and anchor_tandem, could change from one run to the next.
    a_kmer, a_cnt = min(anchor.items(), key=lambda kv: (-kv[1], kv[0])) if anchor else ("", 0)
    f["anchor_frac"] = round(a_cnt / m, 3)
    f["anchor_kmer"] = a_kmer

    # Target/region, and per-read amplicon tags for `amplicon_read_frac` (below): a known
    # primer at the start, or a 16S start within 5 bases of the run's most common start
    # (if that start holds at least 1% of reads; scattered 16S reads in shotgun libraries
    # don't cluster).
    from .targets import read_start, region_features

    starts = [read_start(x) for x in seqs]
    reg = region_features(seqs, str(f["primer_best"]), starts)
    f.update(reg)
    # Strand of reads that land on 16S away from the run's most common start: ~0.5
    # plus-strand for DNA; near 0 or 1 for stranded RNA libraries. Reads at the common
    # start are excluded because amplicon reads all start on one strand.
    es0 = str(reg.get("ecoli_start", ""))
    mapped = [
        x
        for x in starts
        if x is not None and not (es0 and x[0] == es0[0] and abs(x[1] - int(es0[1:])) <= 5)
    ]
    f["rrna_mapped_reads"] = len(mapped)
    f["rrna_plus_frac"] = round(sum(x[0] == "+" for x in mapped) / len(mapped), 3) if mapped else -1
    tagged = [any(hits[k][i] >= 0 for k in hits) for i in range(m)]
    es = str(reg.get("ecoli_start", ""))
    if es and float(reg.get("ecoli_start_frac", 0)) >= 0.01:
        strand, pos = es[0], int(es[1:])
        tagged = [
            t or (x is not None and x[0] == strand and abs(x[1] - pos) <= 5)
            for t, x in zip(tagged, starts, strict=True)
        ]

    # Whole-read redundancy: exact duplicates, then 21-mer reuse across distinct reads.
    uniq = set(seqs)
    f["dup_read_frac"] = round(1 - len(uniq) / m, 3)
    km: Counter[str] = Counter()
    for s in uniq:
        km.update(set(_kmers(s, 21)))
    tot = sum(km.values())
    f["kmer_shared_frac"] = round(sum(c for c in km.values() if c > 1) / tot, 3) if tot else 0.0

    # Base composition and per-cycle entropy over the first 30 cycles.
    gc = [(s.count("G") + s.count("C")) / len(s) for s in seqs]
    f["gc_mean"] = round(statistics.mean(gc), 3)
    f["gc_sd"] = round(statistics.pstdev(gc), 3)
    ent = []
    for i in range(30):
        col = Counter(s[i] for s in seqs if len(s) > i)
        t = sum(col.values())
        ent.append(-sum(c / t * math.log2(c / t) for c in col.values()) if t else 0.0)
    f["start_entropy"] = round(statistics.mean(ent), 3)

    refs = default_rrna_refs() if rrna_ref is None else rrna_ref
    if refs:
        from .rrna import rrna_read_flags

        probe = [Read("", s[:RRNA_PREFIX], "") for s in seqs]
        is_rrna = [False] * m
        for name, (ref, scale) in refs.items():
            flags = rrna_read_flags(probe, ref, scale)
            f[f"{name}_frac"] = round(sum(flags) / m, 3)
            is_rrna = [a or b for a, b in zip(is_rrna, flags, strict=True)]
            if name == "rrna_ssu":  # whole-read 16S/18S: amplicons with random-looking starts
                tagged = [t or g for t, g in zip(tagged, flags, strict=True)]
        # Bacterial small RNAs (tmRNA, 6S, RNase P, SRP; E018): single-copy genes, but among
        # the most abundant transcripts, and kept through rRNA depletion. rRNA reads don't
        # count: some Rfam RNase P sequences share k-mers with SSU rRNA.
        if srna := default_srna_ref():
            hit = rrna_read_flags(probe, *srna)
            f["srna_frac"] = round(
                sum(h and not r for h, r in zip(hit, is_rrna, strict=True)) / m, 4
            )
    # Known controls: PhiX and the synDNA spike-ins (exact canonical 21-mers, E008).
    for name, kset in default_control_sets().items():
        flags = control_read_flags([x[:RRNA_PREFIX] for x in seqs], kset)
        f[f"{name}_frac"] = round(sum(flags) / m, 3)
    # Reads carrying the run's anchor 12-mer near the start, if the anchor is common enough
    # to be a shared amplicon start (catches markers with trimmed primers and no SSU hit,
    # such as ITS; in shotgun runs the anchor holds ~0.2% of reads).
    f["anchor_tandem"] = int(_is_tandem(a_kmer))  # e.g. human satellite (CATTC)n in host DNA
    len_ok = ANCHOR_READ_LEN[0] <= int(f["read_len_median"]) <= ANCHOR_READ_LEN[1]
    down: Counter[str] = Counter()
    for x in seqs:
        i = x[:PRIMER_WINDOW].find(a_kmer) if a_kmer else -1
        j = i + 12 + ANCHOR_DOWNSTREAM_GAP
        if i >= 0 and len(x) >= j + 12:
            down[x[j : j + 12]] += 1
    nd = sum(down.values())
    f["anchor_downstream_frac"] = (
        round(down.most_common(1)[0][1] / nd, 3) if nd >= ANCHOR_DOWNSTREAM_MIN_READS else -1.0
    )
    shared_after = (
        nd < ANCHOR_DOWNSTREAM_MIN_READS
        or float(f["anchor_downstream_frac"]) >= ANCHOR_DOWNSTREAM_MIN
    )
    if (
        float(f["anchor_frac"]) >= ANCHOR_TAG_MIN
        and not f["anchor_tandem"]
        and len_ok
        and shared_after
    ):
        tagged = [t or (a_kmer in x[:PRIMER_WINDOW]) for t, x in zip(tagged, seqs, strict=True)]
    # Share of reads that look amplicon-derived; in a shotgun-like run, the mixed fraction.
    f["amplicon_read_frac"] = round(sum(tagged) / m, 3)
    # Best guess at the marker: named ITS/18S primers, else a 16S region from read starts,
    # else plain 16S when most reads are SSU rRNA.
    if f["primer_target"] and float(f["primer_best_frac"]) >= 0.05:
        f["target_call"] = str(f["primer_target"])
    elif f.get("region_16s") and float(f.get("ecoli_start_frac", 0)) >= 0.05:
        region = str(f["region_16s"])
        if "full-length" in region and int(f["read_len_median"]) > 1200:
            region = "full-length"  # only long reads can span the whole gene
        f["target_call"] = f"16S {region}"
    elif float(f.get("rrna_ssu_frac", 0)) >= 0.5:
        f["target_call"] = "16S"
    else:
        f["target_call"] = ""
    return f


def _is_tandem(kmer: str, max_period: int = 6) -> bool:
    """True if `kmer` is a tandem repeat with a period of at most `max_period`."""
    return any(
        all(kmer[i] == kmer[i + p] for i in range(len(kmer) - p)) for p in range(1, max_period + 1)
    )


def _low_complexity(s: str, k: int = 3) -> bool:
    """True if fewer than 20% of the read's trinucleotides are distinct (DUST-like)."""
    ks = list(_kmers(s, k))
    return bool(ks) and len(set(ks)) < 0.2 * min(len(ks), 64)
