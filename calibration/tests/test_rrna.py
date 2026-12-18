import numpy as np

from seqsniff_cal.reads import Read
from seqsniff_cal.rrna import canonical_kmers, rrna_read_flags, sketch


def _rc(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def test_canonical_is_strand_independent():
    s = "ACGTTGCAAGGCTTAGCCGATNACGGATTACAGGCATTAGCCATG"
    assert sorted(canonical_kmers(s.encode())) == sorted(canonical_kmers(_rc(s).encode()))
    assert len(canonical_kmers(b"ACGTN" * 10)) == 0


def test_read_flags_hit_reference_only():
    rng = np.random.default_rng(0)
    ref_seq = "".join(rng.choice(list("ACGT"), 1500))
    other = "".join(rng.choice(list("ACGT"), 150))
    ref = np.unique(sketch(ref_seq.encode(), scale=4))
    reads = [
        Read("a", ref_seq[100:250], "I" * 150),
        Read("b", _rc(ref_seq[400:550]), "I" * 150),
        Read("c", other, "I" * 150),
    ]
    assert rrna_read_flags(reads, ref, scale=4) == [True, True, False]
