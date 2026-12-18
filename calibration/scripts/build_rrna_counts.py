"""Sketch SILVA at scale 8 and keep every hash with its sequence count, so references
for any coarser scale and min_seqs can be cut from it (FracMinHash sketches nest).
Usage: uv run python scripts/build_rrna_counts.py SILVA.fasta.gz OUT.npz"""

import sys
from pathlib import Path

import numpy as np

from seqsniff_cal.rrna import iter_fasta, sketch

chunks, n = [], 0
for s in iter_fasta(Path(sys.argv[1])):
    chunks.append(np.unique(sketch(s, 8)))
    n += 1
    if len(chunks) >= 20000:  # merge periodically to bound memory
        v, c = np.unique(np.concatenate(chunks), return_counts=True)
        chunks = [np.repeat(v, c)]
vals, counts = np.unique(np.concatenate(chunks), return_counts=True)
np.savez_compressed(sys.argv[2], vals=vals, counts=counts.astype(np.uint32), nseq=n)
print(n, len(vals))
