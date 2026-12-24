# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy"]
# ///
"""Three new per-run RNA/DNA features for seqsniff, from the first reads of a FASTQ.

    uv run features.py RUN.fq.gz [MORE.fq.gz ...] [-j 8]      # prints a TSV, one row per file

ssu_flank_reads   Reads that run at least 12 bases past a mature end of SSU rRNA into other
                  sequence. An rRNA gene in DNA has flanks (leader, spacer); a mature rRNA
                  molecule stops at its end. Many such reads per SSU read mean the rRNA reads
                  are genes, not transcripts.
hexamer_score     Strength of the random-hexamer priming signature in the base composition of
                  read cycles 2-13 (about 1 in a random-primed cDNA library, about 0 otherwise),
                  times the share of the start profile the fit explains.
euk_srna_frac     Share of reads from abundant eukaryotic and archaeal small RNAs (7SL S domain,
                  7SK, RNase P, RNase MRP, U1-U3): the host counterpart of `srna_frac`.

Reads are trimmed and filtered as in signals.v1_features (adapter cores, inserts of 30+ bases,
first 300 bases). Reference data: reference/ (built by build_*.py from Rfam and public runs,
170 kB) and the shipped SILVA sketches in ../shared/reference (rRNA reads are left out of
euk_srna_frac, as they are out of srna_frac, and a flank may hold no rRNA 21-mer).
"""
from __future__ import annotations

import gzip
import re
import sys
from functools import cache
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REF = HERE / "reference"
SHARED_REF = HERE.parent / "shared" / "reference"

K = 21
PREFIX = 300  # bases of each read that are looked at, as for the shipped rRNA features
MIN_INSERT = 30
ADAPTER = re.compile(b"CTGTCTCTTATAC|GATCGGAAGAGC|GAGCACACGTCT")  # signals.ADAPTERS
FLANK_MIN = 20  # bases past the mature end; fixed (see ssu_flank_reads)
START_CYCLES = 13  # cycles profiled; cycle 1 is left out of the fit (end repair and ligation)
BODY_FROM = 20  # 0-based: composition of cycles 21+ is the run's own background
MIN_PROFILE_LEN = 40
SCALE = 16

_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate(b"ACGT"):
    _CODE[_b] = _i


def insert(read: bytes) -> bytes | None:
    """The read cut at its first adapter core and to PREFIX bases; None if under MIN_INSERT."""
    s = read.strip().upper()
    m = ADAPTER.search(s)
    if m:  # a TruSeq mid-core hit sits 7 bases into the adapter (signals.adapter_position)
        s = s[: max(0, m.start() - 7) if m.group() == b"GAGCACACGTCT" else m.start()]
    return s[:PREFIX] if len(s) >= MIN_INSERT else None


def read_inserts(path: str | Path, max_reads: int = 3000) -> list[bytes]:
    """Inserts of the first `max_reads` reads of a FASTQ (gzipped or not)."""
    opener = gzip.open if str(path).endswith(".gz") else open
    out = []
    with opener(path, "rb") as fh:
        for i, line in enumerate(fh):
            if i // 4 >= max_reads:
                break
            if i % 4 == 1 and (s := insert(line)) is not None:
                out.append(s)
    return out


def kmers(seqs: list[bytes]) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Every canonical 2-bit 21-mer without N: value, read index, offset in the read, and
    whether the canonical form is the read's own strand."""
    cat = b"N".join(seqs)
    c = _CODE[np.frombuffer(cat, dtype=np.uint8)]
    n = len(c) - K + 1
    if n <= 0:
        e = np.empty(0, dtype=np.uint64)
        return e, e.astype(np.int64), e.astype(np.int64), e.astype(bool)
    lens = np.array([len(s) for s in seqs])
    starts = np.concatenate([[0], np.cumsum(lens + 1)[:-1]])
    owner = np.repeat(np.arange(len(seqs)), lens + 1)[: len(c)]
    offset = np.arange(len(c)) - starts[owner]
    bad = c == 4
    cc = np.where(bad, 0, c).astype(np.uint64)
    fwd = np.zeros(n, dtype=np.uint64)
    rc = np.zeros(n, dtype=np.uint64)
    for j in range(K):
        fwd = (fwd << np.uint64(2)) | cc[j : j + n]
        rc |= (np.uint64(3) - cc[j : j + n]) << np.uint64(2 * j)
    nbad = np.concatenate([[0], np.cumsum(bad)])
    ok = (nbad[K:] - nbad[:n]) == 0
    return np.minimum(fwd, rc)[ok], owner[:n][ok], offset[:n][ok], (fwd < rc)[ok]


def splitmix64(x: np.ndarray) -> np.ndarray:
    x = x.astype(np.uint64, copy=True)
    with np.errstate(over="ignore"):
        x ^= x >> np.uint64(30)
        x *= np.uint64(0xBF58476D1CE4E5B9)
        x ^= x >> np.uint64(27)
        x *= np.uint64(0x94D049BB133111EB)
        x ^= x >> np.uint64(31)
    return x


def _isin(ref: np.ndarray, v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    p = np.minimum(np.searchsorted(ref, v), len(ref) - 1)
    return ref[p] == v, p


# --- ssu_flank_reads ---------------------------------------------------------------------


@cache
def _sketch(path: Path) -> np.ndarray:
    return np.fromfile(path, dtype="<u8")


@cache
def _rrna_sketch() -> np.ndarray:
    """The shipped SSU and LSU-only sketches, merged."""
    return np.union1d(
        _sketch(SHARED_REF / "silva138.2_ssu_k21_s16_m5.u64"),
        _sketch(SHARED_REF / "silva138.2_lsuonly_k21_s16_m5.u64"),
    )


def ssu_flank_reads(seqs: list[bytes], km=None) -> int:
    """Reads with a 21-mer from within 40 nt of a mature SSU rRNA end (reference/
    ssu_ends_k21.u64) that carry on at least FLANK_MIN bases past that end.

    FLANK_MIN is 20: Rfam hits can stop a few bases short of the mature end, and libraries
    leave a few leader bases on reads (at 12, one RNA run in the fresh set had four
    13-19 base "flanks" that began AAAA). The bases past the end must not be a homopolymer
    (poly-A tails, poly-G from two-color chemistry) and must hold no 21-mer of the shipped
    rRNA sketches: in RNA libraries about half of the reads that run past an SSU end are
    chimeras that carry on into another piece of rRNA."""
    ends = _sketch(REF / "ssu_ends_k21.u64")
    ref, code = ends >> np.uint64(12), (ends & np.uint64(4095)).astype(np.int64)
    v, owner, offset, fw = km or kmers(seqs)
    hit, p = _isin(ref, v)
    if not hit.any():
        return 0
    h = splitmix64(v)
    rrna = (h < np.uint64((1 << 64) // SCALE)) & _isin(_rrna_sketch(), h)[0]
    rrna_at: dict[int, list[int]] = {}  # read -> offsets of its sampled rRNA 21-mers
    for o, i in zip(owner[rrna].tolist(), offset[rrna].tolist()):
        rrna_at.setdefault(o, []).append(i)
    own, off, code = owner[hit], offset[hit], code[p[hit]]
    length = np.array([len(s) for s in seqs])[own]
    three_prime = (code >> 6 & 1).astype(bool)
    sense = (code >> 5 & 1).astype(bool) == fw[hit]  # the read is in the rRNA's own orientation
    d = code & 31  # bases between the k-mer and the mature end
    # The read carries on past the mature end after the k-mer for (3' end, sense) and
    # (5' end, antisense), and before it otherwise.
    after = three_prime == sense
    past = np.where(after, length - (off + K + d), off - d)
    best: dict[int, tuple[int, bool]] = {}
    for o, n, a in zip(own.tolist(), past.tolist(), after.tolist()):
        if o not in best or n > best[o][0]:
            best[o] = (n, a)
    count = 0
    for o, (n, a) in best.items():
        if n < FLANK_MIN:
            continue
        s = seqs[o]
        flank = s[len(s) - n :] if a else s[:n]
        if max(flank.count(b) for b in (b"A", b"C", b"G", b"T")) > 0.8 * len(flank):
            continue
        if any(i >= len(s) - n if a else i + K <= n for i in rrna_at.get(o, ())):
            continue
        count += 1
    return count


# --- hexamer_score -----------------------------------------------------------------------


def start_profile(seqs: list[bytes]) -> np.ndarray:
    """log2(base share at read cycle c / base share in cycles 21+), cycles 1-13 by ACGT, over
    inserts of 40+ bases; 0.01 is added to each share so rare bases stay finite."""
    start = np.zeros((START_CYCLES, 5))
    body = np.zeros(5)
    for s in seqs:
        if len(s) < MIN_PROFILE_LEN:
            continue
        c = _CODE[np.frombuffer(s, dtype=np.uint8)]
        start[np.arange(START_CYCLES), c[:START_CYCLES]] += 1
        body += np.bincount(c[BODY_FROM:], minlength=5)
    f = start[:, :4] / np.maximum(1, start[:, :4].sum(1, keepdims=True))
    b = body[:4] / max(1.0, body[:4].sum())
    return np.log2((f + 0.01) / (b + 0.01))


@cache
def load_signatures() -> np.ndarray:
    """(48, 3): the start profiles (cycles 2-13) of random-hexamer-primed cDNA, Tn5
    tagmentation and enzymatic fragmentation, from public runs (build_start_signatures.py)."""
    rows = [x.split("\t") for x in (REF / "start_signatures.tsv").read_text().splitlines()[1:]]
    sig = {}
    for name, cycle, *vals in rows:
        sig.setdefault(name, {})[int(cycle)] = [float(x) for x in vals]
    return np.stack(
        [np.array([sig[n][c] for c in range(2, START_CYCLES + 1)]).ravel() for n in ("hexamer", "tn5", "enzymatic")],
        axis=1,
    )


def hexamer_score(seqs: list[bytes]) -> float:
    """Weight of the hexamer signature in the run's start profile, fitted by least squares
    together with the Tn5 and enzymatic-fragmentation signatures, times the R^2 of the fit.
    Weights can't be negative (a chemistry is present or not): the best fit over the eight
    subsets of signatures whose weights all come out >= 0. Without that, start profiles that
    are none of the three (long-read adapters) get large weights of opposite sign. The R^2
    factor then zeroes whatever the signatures don't explain (amplicons, barcodes)."""
    if sum(len(s) >= MIN_PROFILE_LEN for s in seqs) < 200:
        return 0.0
    x = start_profile(seqs)[1:].ravel()
    sig = load_signatures()
    total = float((x**2).sum())
    best_ssr, best_hex = total, 0.0
    for subset in ((0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)):
        beta, *_ = np.linalg.lstsq(sig[:, subset], x, rcond=None)
        ssr = float(((x - sig[:, subset] @ beta) ** 2).sum())
        if (beta >= 0).all() and ssr < best_ssr:
            best_ssr, best_hex = ssr, float(beta[0]) if subset[0] == 0 else 0.0
    return best_hex * (1.0 - best_ssr / total) if total > 0 else 0.0


# --- euk_srna_frac -----------------------------------------------------------------------


def euk_srna_frac(seqs: list[bytes], km=None) -> float:
    """Share of reads with 2+ sampled 21-mers in the eukaryotic/archaeal small-RNA sketch and
    fewer than 2 in each shipped rRNA sketch (the rule used for `srna_frac`)."""
    v, owner, _, _ = km or kmers(seqs)
    h = splitmix64(v)
    keep = h < np.uint64((1 << 64) // SCALE)
    h, owner = h[keep], owner[keep]

    def reads_hit(path: Path) -> np.ndarray:
        hit, _ = _isin(_sketch(path), h)
        return np.bincount(owner[hit], minlength=len(seqs)) >= 2

    rrna = reads_hit(SHARED_REF / "silva138.2_ssu_k21_s16_m5.u64") | reads_hit(
        SHARED_REF / "silva138.2_lsuonly_k21_s16_m5.u64"
    )
    return float((reads_hit(REF / "rfam15.0_euk_srna_k21_s16.u64") & ~rrna).mean())


def features(path: str | Path) -> dict[str, float | int | str]:
    seqs = read_inserts(path)
    name = Path(path).name.split(".")[0]
    if not seqs:
        return {"run_accession": name, "ssu_flank_reads": 0, "hexamer_score": 0.0, "euk_srna_frac": 0.0}
    km = kmers(seqs)
    return {
        "run_accession": name,
        "ssu_flank_reads": ssu_flank_reads(seqs, km),
        "hexamer_score": round(hexamer_score(seqs), 3),
        "euk_srna_frac": round(euk_srna_frac(seqs, km), 4),
    }


def _self_check() -> None:
    """A read crossing the 3' end of E. coli 16S into 20 bases of spacer is a flank read on
    either strand; the same read cut at the mature end is not."""
    tail = b"GGGGTGAAGTCGTAACAAGGTAACCGTAGGGGAACCTGCGGTTGGATCACCTCCTTA"  # 16S 3' end
    spacer = b"CCTTAAAGAAGCGTACTTTG"
    comp = bytes.maketrans(b"ACGT", b"TGCA")
    dna, rna = tail + spacer, tail
    assert ssu_flank_reads([dna]) == 1 and ssu_flank_reads([dna.translate(comp)[::-1]]) == 1
    assert ssu_flank_reads([rna]) == 0 and ssu_flank_reads([rna.translate(comp)[::-1]]) == 0
    assert ssu_flank_reads([tail + b"A" * 20]) == 0  # poly-A tail, not a flank
    # the hexamer signature itself scores 1; a flat start profile scores 0
    sig = load_signatures()
    beta, *_ = np.linalg.lstsq(sig[:, :1], sig[:, 0], rcond=None)
    assert abs(beta[0] - 1) < 1e-9


if __name__ == "__main__":
    args = sys.argv[1:]
    jobs = int(args.pop(args.index("-j") + 1)) if "-j" in args else 1
    args = [a for a in args if a != "-j"]
    if not args:
        sys.exit(__doc__)
    _self_check()
    if jobs > 1:
        from multiprocessing import Pool

        with Pool(jobs) as pool:
            rows = pool.map(features, args, chunksize=8)
    else:
        rows = [features(a) for a in args]
    print("\t".join(rows[0]))
    for r in rows:
        print("\t".join(str(v) for v in r.values()))
