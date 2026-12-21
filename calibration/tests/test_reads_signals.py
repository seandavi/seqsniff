import gzip
import random

from seqsniff_cal.reads import Read, gunzip_partial, is_permanent, parse_fastq
from seqsniff_cal.signals import v0_features


def _fq(seqs: list[str]) -> str:
    return "".join(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n" for i, s in enumerate(seqs))


def test_truncated_gzip_keeps_only_complete_records():
    raw = gzip.compress(_fq(["ACGT" * 10] * 50).encode())
    text = gunzip_partial(raw[: len(raw) // 2] if len(raw) > 200 else raw)
    reads = parse_fastq(text.split("\n")[:-1])
    assert all(len(r.seq) == 40 and len(r.qual) == 40 for r in reads)


def test_multimember_gzip():
    raw = gzip.compress(_fq(["AAAA"]).encode()) + gzip.compress(_fq(["CCCC"]).encode())
    assert [r.seq for r in parse_fastq(gunzip_partial(raw).split("\n"))] == ["AAAA", "CCCC"]


def test_amplicon_vs_shotgun_v0():
    rng = random.Random(0)
    primer = "GTGCCAGCAGCCGCGGTAA"  # 515F
    amp = [
        Read(str(i), primer + "".join(rng.choices("ACGT", k=131)), "I" * 150) for i in range(500)
    ]
    shot = [Read(str(i), "".join(rng.choices("ACGT", k=150)), "I" * 150) for i in range(500)]
    fa, fs = v0_features(amp), v0_features(shot)
    assert fa["primer_515F"] == 1.0 and fa["top10_prefix_frac"] == 1.0 and fa["uniq20_frac"] < 0.01
    assert fs["primer_515F"] == 0.0 and fs["uniq20_frac"] == 1.0


def test_adapter_trimming_and_dimers():
    from seqsniff_cal.signals import adapter_position, v1_features

    truseq = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
    assert adapter_position("ACGT" * 10 + truseq) == 41  # core skips the A-tail base
    assert adapter_position(truseq[3:] + "ACGT" * 5) == 0  # 5'-clipped read-through
    assert adapter_position("CTGTCTCTTATACACATCT" + "A" * 30) == 0
    rng = random.Random(1)
    ins = ["".join(rng.choices("ACGT", k=60)) for _ in range(200)]
    reads = [Read(str(i), s + truseq + "A" * 56, "I" * 150) for i, s in enumerate(ins)]
    reads += [Read("d", truseq + "A" * 116, "I" * 150)] * 100
    f = v1_features(reads)
    assert f["dimer_frac"] == round(100 / 300, 3) and f["informative_reads"] == 200
    assert f["insert_len_median"] == 61 and float(f["anchor_frac"]) < 0.1


def test_permanent_fastq_dump_errors():
    assert is_permanent("err: item not found while constructing within virtual database module")
    assert is_permanent(
        "failed to resolve accession 'SRR1' - Access denied - please request permission"
    )
    assert not is_permanent(
        "err: timeout exhausted while reading file within network system module"
    )
