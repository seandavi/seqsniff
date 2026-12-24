# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy"]
# ///
"""Build reference/start_signatures.tsv: the read-start base profiles of three library
chemistries, from public runs that are not in the dev set.

    uv run build_start_signatures.py ref/hexamer reference/start_signatures.tsv

Each signature is the per-cell median of `features.start_profile` over the first 3,000 reads
of a set of ENA runs (the median ignores the minority of runs made some other way):

hexamer    29 RNA-Seq runs, 10 species from bacteria to human, 2012-2026 (picked.tsv)
tn5        24 WGS runs whose library protocol names Nextera (picked_nextera.tsv)
enzymatic  16 WGS runs whose protocol names KAPA HyperPlus or Fragmentase (picked_enz.tsv)

Runs were taken by rule, not by how they look: ENA portal search by species or protocol text,
one run per study (the lowest accession), studies at evenly spaced ranks, dev studies left
out. The picked*.tsv files list accession, study and URL; fq*/RUN.txt hold the read sequences
(first ~0.5 MB of each first-mate FASTQ).
"""
import sys
from pathlib import Path

import numpy as np

from features import START_CYCLES, insert, start_profile

SETS = {"hexamer": "fq", "tn5": "fq_nextera", "enzymatic": "fq_enz"}


def main(src: str, out: str) -> None:
    lines = ["signature\tcycle\tA\tC\tG\tT"]
    for name, sub in SETS.items():
        profiles = []
        for f in sorted(Path(src, sub).glob("*.txt")):
            seqs = [s for s in map(insert, f.read_bytes().split()) if s is not None]
            if len(seqs) >= 1000:
                profiles.append(start_profile(seqs))
        med = np.median(np.array(profiles), axis=0)
        print(name, len(profiles), "runs")
        for c in range(START_CYCLES):
            lines.append(f"{name}\t{c + 1}\t" + "\t".join(f"{x:.3f}" for x in med[c]))
    Path(out).write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
