"""Read-start chemistry and joint host rRNA evidence, from first mates only.

uv run features.py RUN.fq.gz
uv run features.py --panel ../shared/reads > new_features.tsv

The two FASTA records are NR_003286 (18S) and NR_003287 (28S), uppercased
from https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/refMrna.fa.gz
(2019-10-14 snapshot, SHA256 e8c738c54ddc345a89fa7a205b81d76240a84676a0aedafa4b8641e4b7a8d0ae).
"""
import argparse
import csv
import gzip
import re
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import islice
from pathlib import Path

BASES = b"ACGT"
COMPLEMENT = bytes.maketrans(BASES, BASES[::-1])
ADAPTER = re.compile(b"CTGTCTCTTATAC|GATCGGAAGAGC|GAGCACACGTCT")
K = 32  # longest exact key in a u64
COLUMNS = ("hexamer_gc_delta", "palindrome9", "host_rrna_floor")


def reference_keys(accession):
    lines = Path(__file__).with_name(accession + ".fa").read_bytes().splitlines()
    seq = b"".join(lines[1:])
    if lines[0] != b">" + accession.encode() or not seq or set(seq) - set(BASES):
        raise ValueError(f"invalid reference for {accession}")
    return {s[i:i+K] for s in (seq, seq.translate(COMPLEMENT)[::-1])
            for i in range(len(s) - K + 1)}


SSU = reference_keys("NR_003286")
LSU = reference_keys("NR_003287")
HOST = SSU ^ LSU  # ignore any sequence shared by the two subunits


def inserts(path):
    # Same 300-base probe, adapter cores, mid-core offset and minimum insert as signals.py.
    with gzip.open(path, "rb") as f:
        for line in islice(f, 1, 4 * 3000, 4):
            seq = line[:300].strip().upper()
            m = ADAPTER.search(seq)
            if m:
                offset = 7 if m[0] == b"GAGCACACGTCT" else 0
                seq = seq[:max(0, m.start() - offset)]
            if len(seq) >= 30:
                yield seq


def start_scores(unique):
    # Drop ambiguous calls per cycle, not the entire read. For a missing
    # cycle use the background, i.e. make it contribute no positional bias.
    counts = [Counter(s[i] for s in unique) for i in range(30)]
    totals = [sum(c[b] for b in BASES) for c in counts]
    body = sum(totals[15:])
    if not body:
        return 0.0, 0.0
    background = [sum(c[b] for c in counts[15:]) / body for b in BASES]
    bias = [[c[b] / n - bg if n else 0.0 for b, bg in zip(BASES, background)]
            for c, n in zip(counts[:12], totals)]
    gc = [c + g for _, c, g, _ in bias]
    # Require the priming hexamer to be GC-rich relative to BOTH its
    # immediate neighbor and the body, not just followed by an AT dip.
    delta = (sum(gc[:6]) - max(0, sum(gc[6:]))) / 6
    # Tn5's 9-base stagger: project the bias onto its reverse complement.
    # Unlike a cosine, this is small even for symmetric but very weak bias.
    dot = sum(bias[i][j] * bias[8-i][3-j] for i in range(9) for j in range(4))
    norm = sum(x * x for cycle in bias[:9] for x in cycle) ** 0.5
    return delta, dot / norm if norm else 0.0


def features(path):
    seqs = Counter(inserts(path))
    delta, palindrome = start_scores(seqs)
    ssu = lsu = 0
    for s, count in seqs.items():
        for i in range(len(s) - K + 1):
            key = s[i:i+K]
            if key in HOST:
                if key in SSU:
                    ssu += count
                else:
                    lsu += count
                break  # one subunit per read
    return delta, palindrome, min(ssu, lsu) / max(1, seqs.total())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("--panel", action="store_true", help="process a directory of RUN.fq.gz files")
    args = parser.parse_args()
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(("run_accession", *COLUMNS))
    if args.panel:
        paths = sorted(args.path.glob("*.fq.gz"))
        with ProcessPoolExecutor(max_workers=6) as pool:
            for path, values in zip(paths, pool.map(features, paths)):
                out.writerow((path.name.removesuffix(".fq.gz"), *values))
    else:
        out.writerow((args.path.name.removesuffix(".fq.gz"), *features(args.path)))
