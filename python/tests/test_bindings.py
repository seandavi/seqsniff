import random

import seqsniff


def test_amplicon_vs_shotgun():
    rng = random.Random(0)
    amp = ["GTGCCAGCAGCCGCGGTAA" + "".join(rng.choices("ACGT", k=131)) for _ in range(500)]
    shot = ["".join(rng.choices("ACGT", k=150)) for _ in range(500)]
    a, s = seqsniff.classify(amp), seqsniff.classify(shot)
    assert a["verdict"]["verdict"] == "amplicon" and a["features"]["primer_best"] == "515F"
    assert s["verdict"]["verdict"] == "shotgun"
    assert seqsniff.features(shot)["uniq20_frac"] == 1.0


def test_low_info_by_read_count():
    shot = ["ACGT" * 40] * 200
    assert seqsniff.classify(shot, read_count=50)["verdict"]["verdict"] == "low-info"


def test_local_fastq(tmp_path):
    p = tmp_path / "x.fastq"
    rng = random.Random(1)
    p.write_text("".join(f"@r{i}\n{(s := ''.join(rng.choices('ACGT', k=100)))}\n+\n{'I' * 100}\n" for i in range(300)))
    (r,) = seqsniff.probe([str(p)])
    assert r["verdict"] == "shotgun" and r["reads_sampled"] == 300
