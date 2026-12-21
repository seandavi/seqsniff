"""Write the embedded bacterial small-RNA reference chosen in E018.

Rfam families tmRNA (RF00023), 6S (RF00013), bacterial RNase P A and B (RF00010,
RF00011) and the small bacterial SRP RNA (RF00169): FracMinHash k=21 at scale 1/16, the
hash of the rRNA references, with homopolymer runs of 8+ masked first (poly-A/T k-mers
matched shotgun reads in E018). Sorted, unique, little-endian u64.
Usage: uv run python scripts/write_srna_reference.py RFAM_FASTA_DIR ../reference
"""

import re
import sys
from pathlib import Path

import numpy as np

from seqsniff_cal.rrna import iter_fasta, sketch

src, dst = Path(sys.argv[1]), Path(sys.argv[2])
FAMILIES = ["RF00023", "RF00013", "RF00010", "RF00011", "RF00169"]
SCALE = 16
HOMOPOLYMER = re.compile(rb"A{8,}|C{8,}|G{8,}|T{8,}|U{8,}")
hs = [
    sketch(HOMOPOLYMER.sub(lambda m: b"N" * len(m.group()), s), SCALE)
    for rf in FAMILIES
    for s in iter_fasta(src / f"{rf}.fa.gz")
]
ref = np.unique(np.concatenate(hs))
ref.astype("<u8").tofile(dst / f"rfam15.2_srna_k21_s{SCALE}.u64")
print(len(ref))
