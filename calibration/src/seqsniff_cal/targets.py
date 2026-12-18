"""Amplicon target and region (issue #4).

16S: where reads start on E. coli 16S coordinates (the standard numbering), found by
exact 11-mer matches between the first 70 bases of each read and E. coli K-12 16S on
either strand. A forward read starts near its forward primer (or just after it, if the
primer was trimmed); a reverse read starts at its reverse primer's 5' end, which is
the high coordinate. The start implies the region boundary, and with it the usual
regions.

ITS and 18S come from primer names, since E. coli coordinates don't apply.
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path

REFERENCE_DIR = Path(__file__).resolve().parents[3] / "reference"
K = 11
_COMP = str.maketrans("ACGT", "TGCA")

# (strand, start window on E. coli 16S) -> regions consistent with a read starting there.
# Windows cover the primer's 5' end and the first base after it (trimmed primers).
REGION_STARTS = [
    ("+", -150, 0, "full-length"),  # long reads: adapter and barcode before 27F
    ("+", 1, 40, "V1-V2|V1-V3|full-length"),
    ("+", 330, 375, "V3-V4|V3-V5"),
    ("+", 505, 545, "V4|V4-V5"),
    ("+", 960, 1000, "V6-V8"),
    ("-", 330, 365, "V1-V2"),
    ("-", 510, 545, "V1-V3"),
    ("-", 770, 815, "V3-V4|V4"),
    ("-", 895, 935, "V4-V5|V3-V5"),
    ("-", 1380, 1415, "V6-V8|V9"),
    ("-", 1480, 1700, "full-length"),
]
PRIMER_TARGET = {
    "ITS1F": "ITS1",
    "ITS1": "ITS1",
    "ITS2": "ITS1",
    "ITS3": "ITS2",
    "fITS7": "ITS2",
    "ITS4": "ITS2",
    "TAReukF": "18S V4",
    "TAReukR": "18S V4",
    "1391F": "18S V9",
    "EukBr": "18S V9",
}


def _ecoli() -> str:
    lines = (REFERENCE_DIR / "ecoli_16S.fa").read_text().split("\n")
    return "".join(x.strip() for x in lines[1:]).upper()


_INDEX: dict[str, list[tuple[int, str]]] | None = None


def _index() -> dict[str, list[tuple[int, str]]]:
    global _INDEX
    if _INDEX is None:
        e = _ecoli()
        idx: dict[str, list[tuple[int, str]]] = {}
        for i in range(len(e) - K + 1):
            km = e[i : i + K]
            idx.setdefault(km, []).append((i + 1, "+"))  # 1-based start of the k-mer
            idx.setdefault(km[::-1].translate(_COMP), []).append((i + K, "-"))  # its last base
        _INDEX = idx
    return _INDEX


def read_start(seq: str, window: int = 70) -> tuple[str, int] | None:
    """(strand, E. coli coordinate of the read's first base), by majority over k-mers.

    Votes are binned to 10 bases so indel errors (ONT, 454, Ion) don't split them; the
    position is the median vote in the winning bin. Reads over 600 bases are searched
    over their first 200, since long-read adapters and barcodes come first.
    """
    idx = _index()
    if len(seq) > 600:
        window = 200
    votes: dict[tuple[str, int], list[int]] = {}
    for i in range(max(0, min(window, len(seq) - K + 1))):
        for pos, strand in idx.get(seq[i : i + K], ()):
            start = pos - i if strand == "+" else pos + i
            votes.setdefault((strand, start // 10), []).append(start)
    if not votes:
        return None
    (strand, _), vs = max(votes.items(), key=lambda kv: len(kv[1]))
    return (strand, sorted(vs)[len(vs) // 2]) if len(vs) >= 2 else None


def region_features(
    seqs: list[str], primer_best: str = "", starts_all: list[tuple[str, int] | None] | None = None
) -> dict[str, str | float | int]:
    """Most common read start on E. coli 16S, the share of reads that start there (+-5),
    and the regions it implies. `starts_all` may pass precomputed `read_start` values."""
    if starts_all is None:
        starts_all = [read_start(s) for s in seqs]
    starts = [x for x in starts_all if x is not None]
    f: dict[str, str | float | int] = {
        "ecoli_mapped_frac": round(len(starts) / max(1, len(seqs)), 3)
    }
    if starts:
        (strand, pos), _ = Counter(starts).most_common(1)[0]
        near = sum(1 for st, p in starts if st == strand and abs(p - pos) <= 5)
        f["ecoli_start"] = f"{strand}{pos}"
        f["ecoli_start_frac"] = round(near / len(seqs), 3)
        f["region_16s"] = next(
            (r for st, lo, hi, r in REGION_STARTS if st == strand and lo <= pos <= hi), ""
        )
    f["primer_target"] = PRIMER_TARGET.get(primer_best, "")
    return f
