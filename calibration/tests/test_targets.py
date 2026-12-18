from seqsniff_cal.targets import _ecoli, read_start, region_features


def _rc(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def test_read_start_maps_both_strands():
    e = _ecoli()
    assert read_start(e[514:664]) == ("+", 515)  # starts at 515F
    assert read_start("NNNN" + e[533:680]) == ("+", 530)  # 4 leading bases shift the start
    assert read_start(_rc(e[655:806])) == ("-", 806)  # starts at 806R's 5' end


def test_region_v4_trimmed_primer():
    e = _ecoli()
    f = region_features([e[533:683]] * 50)  # EMP-style read 1, primer removed
    assert f["region_16s"] == "V4|V4-V5" and f["ecoli_start_frac"] == 1.0
