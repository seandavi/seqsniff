# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy"]
# ///
"""Build reference/ssu_ends_k21.u64: 21-mers that sit within 40 nt of a mature SSU rRNA end.

Input: Rfam 15.0 `fasta_files/RFxxxxx.fa.gz` for the three SSU rRNA families (public, CC0;
https://ftp.ebi.ac.uk/pub/databases/Rfam/15.0/fasta_files/). Only full-length members are
used, so that the first and last base of a sequence are the ends of the mature rRNA. Nothing here
comes from the dev reads.

    uv run build_ssu_ends.py RFAM_DIR reference/ssu_ends_k21.u64

SSU only. The ends of bacterial LSU rRNA were tried and dropped: many bacteria keep 3' trailers
on mature 23S, so reads run past the Rfam model's end in RNA libraries too (report.md).

Each entry is one little-endian u64: (canonical 2-bit 21-mer << 12) | code, sorted, where
code = family << 7 | end << 6 | sense_is_canonical << 5 | d;  family is the index in FAMILIES,
end 0 = 5' end, 1 = 3' end; d (0..19) is the number of bases between the k-mer and that end of
the mature rRNA.
A k-mer is kept if at least MIN_SEQS full-length sequences have it at the same end and offset,
and it never occurs in the interior of any full-length sequence of any family (so a read that
runs on past it cannot simply be running on into rRNA).
"""
import gzip, sys
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

K, WINDOW, MIN_SEQS = 21, 40, 3
# family: (name, shortest and longest length accepted as full-length)
FAMILIES = {
    "RF00177": ("SSU bacteria", 1450, 1650), "RF01959": ("SSU archaea", 1440, 1560),
    "RF01960": ("SSU eukarya", 1700, 2400),
}
COMP = str.maketrans("ACGT", "TGCA")
CODE = {c: i for i, c in enumerate("ACGT")}


def fasta(path):
    name, seq = None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if name:
                    yield "".join(seq).upper().replace("U", "T")
                name, seq = line, []
            else:
                seq.append(line.strip())
    if name:
        yield "".join(seq).upper().replace("U", "T")


def enc(kmer: str) -> int:
    v = 0
    for c in kmer:
        v = v << 2 | CODE[c]
    return v


def main(rfam_dir: str, out: str) -> None:
    ends: dict[str, Counter] = defaultdict(Counter)  # sense k-mer -> {(family, end, d): sequences}
    interior: set[str] = set()
    full = []
    for fi, (fam, (_, lo, hi)) in enumerate(FAMILIES.items()):
        seqs = {s for s in fasta(Path(rfam_dir) / f"{fam}.fa.gz") if lo <= len(s) <= hi}
        full.append((fam, seqs))
        for s in seqs:
            for d in range(WINDOW - K + 1):
                ends[s[d : d + K]][(fi, 0, d)] += 1
                ends[s[len(s) - K - d : len(s) - d]][(fi, 1, d)] += 1
    cand = {k for k, c in ends.items() if set(k) <= set("ACGT") and max(c.values()) >= MIN_SEQS}
    cand_rc = {k[::-1].translate(COMP) for k in cand}
    for fam, seqs in full:  # interior k-mers of any family, either strand
        for s in seqs:
            for i in range(WINDOW + 5, len(s) - WINDOW - 5 - K + 1):
                k = s[i : i + K]
                if k in cand or k in cand_rc:
                    interior.add(k)
    interior |= {k[::-1].translate(COMP) for k in interior}
    packed = {}
    for k in cand - interior:
        (fi, end, d), n = ends[k].most_common(1)[0]
        if n < 0.9 * sum(ends[k].values()) or max(k.count(b) for b in "ACGT") > 14:
            continue
        rc = k[::-1].translate(COMP)
        f, r = enc(k), enc(rc)
        packed[min(f, r)] = fi << 7 | end << 6 | (f < r) << 5 | d
    arr = np.array(sorted(c << 12 | code for c, code in packed.items()), dtype="<u8")
    arr.tofile(out)
    print(f"{len(cand)} candidates, {len(cand & interior)} also interior, {len(arr)} kept, {arr.nbytes} bytes")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
