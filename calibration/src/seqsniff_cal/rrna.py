"""Whole-read rRNA fraction from an embedded k-mer sketch (issues #3, #18).

The reference is a FracMinHash sketch of canonical k-mers from SILVA SSU (and LSU)
sequences: k-mers whose 64-bit hash falls below 2^64/scale, kept if they occur in at
least `min_seqs` reference sequences. Reads are sketched the same way, and a read counts
as rRNA if at least `min_hits` of its sampled k-mers are in the reference.

The hash is splitmix64's finalizer on the 2-bit encoded canonical k-mer
(A=0, C=1, G=2, T=3, first base in the most significant bits), so the Rust port can
reproduce it bit for bit.
"""

from __future__ import annotations

import gzip
from collections.abc import Iterator
from pathlib import Path

import numpy as np

from .reads import Read

K = 21
_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate(b"ACGT"):
    _CODE[_b] = _i
    _CODE[_b + 32] = _i  # lowercase
_CODE[ord("U")] = 3
_CODE[ord("u")] = 3
M64 = np.uint64(0xFFFFFFFFFFFFFFFF)


def splitmix64(x: np.ndarray) -> np.ndarray:
    x = x.astype(np.uint64, copy=True)
    with np.errstate(over="ignore"):
        x ^= x >> np.uint64(30)
        x *= np.uint64(0xBF58476D1CE4E5B9)
        x ^= x >> np.uint64(27)
        x *= np.uint64(0x94D049BB133111EB)
        x ^= x >> np.uint64(31)
    return x


def canonical_kmers(seq: bytes, k: int = K) -> np.ndarray:
    """2-bit canonical k-mer values for every window without an ambiguous base."""
    c = _CODE[np.frombuffer(seq, dtype=np.uint8)]
    if len(c) < k:
        return np.empty(0, dtype=np.uint64)
    bad = c == 4
    c = np.where(bad, 0, c).astype(np.uint64)
    w = np.lib.stride_tricks.sliding_window_view(c, k)
    shifts = np.arange(2 * (k - 1), -1, -2, dtype=np.uint64)
    fwd = np.bitwise_or.reduce(w << shifts, axis=1)
    rc = np.bitwise_or.reduce((np.uint64(3) - w[:, ::-1]) << shifts, axis=1)
    ok = ~np.lib.stride_tricks.sliding_window_view(bad, k).any(axis=1)
    return np.minimum(fwd, rc)[ok]


def sketch(seq: bytes, scale: int, k: int = K) -> np.ndarray:
    h = splitmix64(canonical_kmers(seq, k))
    return h[h < np.uint64((1 << 64) // scale)]


def iter_fasta(path: Path) -> Iterator[bytes]:
    with gzip.open(path, "rb") as fh:
        seq: list[bytes] = []
        for line in fh:
            if line.startswith(b">"):
                if seq:
                    yield b"".join(seq)
                seq = []
            else:
                seq.append(line.strip())
        if seq:
            yield b"".join(seq)


def build_reference(fastas: list[Path], scale: int, min_seqs: int, k: int = K) -> np.ndarray:
    """Sorted unique hashes of sketched k-mers seen in >= min_seqs reference sequences."""
    chunks: list[np.ndarray] = []
    for f in fastas:
        for s in iter_fasta(f):
            chunks.append(np.unique(sketch(s, scale, k)))
    allh = np.concatenate(chunks)
    vals, counts = np.unique(allh, return_counts=True)
    return vals[counts >= min_seqs]


def load_reference(path: Path) -> np.ndarray:
    return np.fromfile(path, dtype="<u8")


def rrna_read_flags(
    reads: list[Read], ref: np.ndarray, scale: int, min_hits: int = 2, k: int = K
) -> list[bool]:
    """Per read: at least `min_hits` sampled k-mers are in `ref` (sorted, unique)."""
    if not reads or len(ref) == 0:
        return [False] * len(reads)
    sk = [sketch(r.seq.encode(), scale, k) for r in reads]
    allh = np.concatenate(sk)
    owner = np.repeat(np.arange(len(sk)), [len(x) for x in sk])
    pos = np.searchsorted(ref, allh)
    hit = (pos < len(ref)) & (ref[np.minimum(pos, len(ref) - 1)] == allh)
    counts = np.bincount(owner[hit], minlength=len(sk))
    return [bool(c >= min_hits) for c in counts]
