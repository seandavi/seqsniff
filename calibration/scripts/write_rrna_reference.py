"""Write the embedded rRNA references (little-endian u64 hashes, sorted) chosen in E002.
Usage: uv run python scripts/write_rrna_reference.py SILVA_SKETCH_DIR ../reference"""

import sys
from pathlib import Path

import numpy as np

src, dst = Path(sys.argv[1]), Path(sys.argv[2])
SCALE, MIN_SEQS = 16, 5


def cut(gene: str, min_seqs: int) -> np.ndarray:
    z = np.load(src / f"silva_{gene}_s8.npz")
    keep = (z["vals"] < np.uint64((1 << 64) // SCALE)) & (z["counts"] >= min_seqs)
    return z["vals"][keep]


ssu = cut("SSU", MIN_SEQS)
lsu = np.setdiff1d(cut("LSU", MIN_SEQS), cut("SSU", 1), assume_unique=True)
ssu.astype("<u8").tofile(dst / f"silva138.2_ssu_k21_s{SCALE}_m{MIN_SEQS}.u64")
lsu.astype("<u8").tofile(dst / f"silva138.2_lsuonly_k21_s{SCALE}_m{MIN_SEQS}.u64")
print(len(ssu), len(lsu))
