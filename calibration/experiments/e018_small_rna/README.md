# E018: A second RNA signal from always-expressed bacterial small RNAs (#18)

**Question.** v1 detects RNA libraries by LSU rRNA (≥ 2%) and by strand. Both fail for
unstranded, rRNA-depleted metatranscriptomes (PRJNA716119, held out since v1).

- **The candidate signal:** tmRNA, 6S RNA, RNase P RNA and the SRP RNA. They're
  single-copy genes, about 1.5 kb of a ~4 Mb genome together, so DNA reads rarely hit
  them. But they're among the most abundant transcripts in a bacterial cell, and rRNA
  depletion leaves them in.
- **The question:** does their read share separate RNA from DNA?

**Method.**

- **Reference.** Rfam 15.2 families RF00023 (tmRNA), RF00013 (6S), RF00010 and RF00011
  (bacterial RNase P A and B) and RF00169 (small bacterial SRP); about 31k sequences.
  RF01854 (large bacterial SRP) isn't on the Rfam FTP site under that name. They're
  sketched with the rRNA references' FracMinHash (k = 21) at scales 1/2, 1/4 and 1/16,
  and a read hits with ≥ 2 sampled k-mers in the reference.
- **Counting.** `run.py` counts hits in the cached first 3,000 reads of every benchmark
  run (`per_run.tsv`), by family and scale.
- **The candidate rule.** "a run the shipped rule calls shotgun is a metatranscriptome
  when its small-RNA share ≥ t". It's scored for t from 0.2% to 2%, with t chosen on
  train (`rule_grid.tsv`, `rule_changes.tsv`).
- **Eukaryotic and host small RNAs are left out on purpose** (e.g. human 7SL SRP RNA).
  They would turn this into a host-RNA detector, which is #47's job.

**First pass: contamination.**

- **Where it came from.** All of it in one family: RNase P A (RF00010) matched host-rich
  shotgun runs, e.g. 84 reads per run in PRJEB60557 clinical mNGS. 92% of those reads
  were SSU rRNA reads; the rest were poly-A/T stretches.
- **Fixes.** Homopolymer runs (8+) in the reference are masked, and reads already called
  SSU or LSU rRNA don't count. tmRNA and 6S were clean from the start.

**Result (after cleaning).**

| | Amplicon (324) | Low-info (53) | Mixed (6) | Shotgun (510) | Metatranscriptome (75) |
|---|---|---|---|---|---|
| Small-RNA share, max | 0 | 0 | 0.1% | 0.23% | 23% |

These are figures for the shipped feature. It's computed like the other rRNA fractions,
on adapter-trimmed informative reads, first 300 bases, rRNA reads excluded. The
experiment's own counts, on raw reads, were similar (shotgun 99th percentile 0.47%).

- **By metatranscriptome study (median).**
  - PRJNA398089: 11.8%.
  - PRJNA716119: 2.7%; the v1 misses.
  - PRJNA642723: 0.3% (stranded, already caught by strand).
  - PRJNA540900: 0.02%.
  - PRJNA922078 and PRJNA687136: 0. The first pass's hits for PRJNA922078 were all
    RNase P/rRNA artifacts.
- **The rule (scale 1/16, t = 1%).**
  - Train is unchanged at 660/701, the same for every t from 0.75% to 2%.
  - Held-out goes from 256 to 260 of 267: 4 of the 5 PRJNA716119 runs v1 has always
    missed.
  - The fifth (SRR14039784) has 0.17%.
  - At t = 0.5%, shotgun runs from a train study (PRJNA820119) start flipping.
- **Scale.** 1/16 gives the same calls as 1/4 at a quarter of the size (2.2 MB vs 8.9
  MB). The binary grows from 12 MB to 14.7 MB.

**What it means.**

- **It works where it was meant to:** RNA libraries with bacterial RNA in them. 4 of the
  6 held-out runs v1 got wrong on the original benchmark now come out right. That
  benchmark's held-out accuracy goes from 0.971 to 0.994, and the margin is about 4×
  (shotgun max 0.23% vs 1%).
- **It can't help host-dominated RNA,** where bacterial reads are few: nasopharyngeal
  SARS-CoV-2 swabs (PRJNA687136), or total RNA from host-rich samples (PRJNA540900).
- **PRJNA922078 is still missed.** Unstranded, LSU 0.8%, no small-RNA reads at 3k.
- **What's left for #18 and #47:** these are host and very-low-microbial RNA, not a
  failing microbial RNA signal.
- **The held-out gain is clean.** PRJNA716119 has been held out since E005. The signal
  came from biology (the #18 issue), and t was chosen on train, where every t in the
  safe range gives the same score.

**Decision.** Ship it.

- `srna_frac` is a new feature, from `reference/rfam15.2_srna_k21_s16.u64`
  (`scripts/write_srna_reference.py`).
- The new rule goes just before shotgun: `metatranscriptome.min_srna_frac = 0.01` in
  `thresholds.toml`.
- Rust and Python agree on every feature (`just parity`). The verdicts after the change
  are in `after/` and are the benchmark test's fixture.
- The corpus verdicts (E013) are still 0.1.0's.
