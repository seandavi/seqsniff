from seqsniff_cal.decide import decide, label_check, load_thresholds

T = load_thresholds()
BASE = {
    "reads_sampled": 3000,
    "informative_frac": 1.0,
    "amplicon_read_frac": 0.003,
    "rrna_lsu_frac": 0.003,
    "rrna_mapped_reads": 30,
    "rrna_plus_frac": 0.5,
    "target_call": "",
}


def v(**kw):
    return decide(BASE | kw, T, kw.pop("read_count", None) if "read_count" in kw else None)[
        "verdict"
    ]


def test_rule_order():
    assert v() == "shotgun"
    assert v(amplicon_read_frac=0.98, target_call="16S V4|V4-V5") == "amplicon"
    assert v(amplicon_read_frac=0.3) == "mixed"
    assert v(amplicon_read_frac=0.5, rrna_lsu_frac=0.3) == "metatranscriptome"  # LSU first
    assert v(amplicon_read_frac=0.5, rrna_lsu_frac=0.3, primer_ITS_frac=0.5) == "amplicon"  # #86
    assert v(rrna_lsu_frac=0.3, primer_ITS_frac=0.5) == "metatranscriptome"
    assert v(rrna_plus_frac=0.01) == "metatranscriptome"  # stranded RNA
    assert v(informative_frac=0.2) == "low-info"
    assert decide(BASE, T, read_count=40)["verdict"] == "low-info"


def test_label_check():
    assert label_check("amplicon", "WGS") == "label=WGS verdict=amplicon"
    assert label_check("shotgun", "WGS") == ""
    assert label_check("amplicon", "OTHER") == ""  # OTHER makes no claim
