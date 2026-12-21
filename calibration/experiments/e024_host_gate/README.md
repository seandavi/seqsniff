# E024: A `host-dominated` gate? No: the errors it was meant for aren't host-dominated

**Question (#47).** Batch 2's confidently wrong runs included plasma cfDNA (PRJEB21872,
PRJEB100700), CSF RNA (PRJNA752873) and host-rich stool RNA (PRJNA727609). The plan:

- give runs that are mostly human a `host-dominated` verdict instead of forcing a class;
- detect them with E009's embedded CHM13 sketch.

Two questions: does the sketch separate host-dominated runs, and are those runs the ones
being miscalled?

**Method.**

- **Truth.** The first 3,000 reads, adapter-trimmed, mapped to T2T-CHM13 with
  `minimap2 -x sr -c`; a read is human if one alignment covers ≥ 80% of it at ≥ 90%
  identity (as E009).
- **Estimate.** E009's sketch (CHM13 minus all SILVA SSU/LSU k-mers) at scales 1/2000 and
  1/4000.
- **Runs.** 2,448 corpus candidates outside the benchmark (up to 350 per body site, 5 per
  study; `calibration.tsv`), and all 1,330 benchmark runs (`benchmark.tsv`).

**Result 1: a small genome sketch doesn't separate host-dominated runs.**

- **Correlation with mapping:** 0.81 at 1/2000 and 0.73 at 1/4000 (calibration set).
- **Runs ≥ 90% human by mapping (134):** sketch hit share 0.10 at the 5th percentile, 0.62
  at the median.
- **Runs < 50% human:** sketch up to 0.63 at the 99th percentile, 0.96 at the maximum.
- **Low outliers** (mapped ≥ 0.9, sketch < 0.3; 21 runs): nasopharyngeal and skin
  samples, likely dominated by human rRNA and mitochondrial reads. Those map to CHM13,
  but their k-mers were removed with SILVA, which includes human rRNA.
- **High outliers** (mapped < 0.5, sketch ≥ 0.6; 29 runs): satellite-rich deposits, as
  E009 found.

**Result 2: host-dominated runs are mostly called correctly** (benchmark, E023 verdicts):

| Mapped human | Runs (studies) | Correct |
|---|---|---|
| < 0.5 | 1,232 (79) | 0.946 |
| 0.5–0.8 | 56 (15) | 0.821 |
| 0.8–0.9 | 21 (7) | 0.619 |
| ≥ 0.9 | 21 (11) | 0.857 |

The 0.8–0.9 errors are PRJNA1228250 (32–45 bp reads, already `unlike-training`) and
PRJNA922078.

**The targeted studies aren't host-dominated.**

| Study | Mapped human |
|---|---|
| PRJEB21872 (plasma cfDNA) | 0.00: host-depleted before upload |
| PRJNA727609 (stool RNA) | 0.00 |
| PRJEB100700 (cfDNA) | ~0.5 |
| PRJNA752873 (CSF) | ~0.5–0.7 |

They're **low-biomass deposits**: what remains after host removal is a little microbial
DNA, often reagent contaminants (*Pseudomonas* in PRJEB21872).

**Decision.**

- **No `host-dominated` gate.** It wouldn't fix the errors that motivated it, and an
  embeddable sketch can't make the call reliably. A per-read human signal (rDNA, mtDNA,
  Alu/L1, satellites) could, but isn't needed for that.
- **Low-biomass, host-depleted deposits are a stated limit.** The reads that remain don't
  show the library the authors built (e.g. a cfDNA shotgun library that now holds mostly
  contaminant rRNA).
- **#47's other goal stays open:** negative controls (isolates, eukaryotes).
- **The mapping truth is kept** (`benchmark.tsv`, `calibration.tsv`) as a per-run human
  fraction for future work.
