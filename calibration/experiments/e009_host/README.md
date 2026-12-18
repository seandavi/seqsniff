# E009: A rough host (human) DNA fraction from an embedded sketch (partial; not shipped)

**Question.** Issue #19 asks whether a small embedded k-mer set can estimate the human
DNA fraction of a run within a documented tolerance of a real host-mapping baseline.

**Method.**

1. **Reads.** We took 299 shotgun, metatranscriptome and mixed benchmark runs (233
   train, 66 held-out) and their informative reads, adapter-trimmed and at least 30 bp,
   from the first 3,000 (135,067 reads).
2. **Baseline.** minimap2 2.28 `-x sr -c` against T2T-CHM13v2.0 (GCF_009914755.1). A
   read is human if one alignment covers ≥ 80% of it at ≥ 90% identity.
3. **Estimate.** We built a FracMinHash sketch of CHM13's canonical 21-mers with
   `examples/sketch_fasta.rs` (scale 1/500: 4.5 M hashes, built in 42 s). Coarser
   scales are subsets of it. The estimate is the share of a run's sketched read k-mers
   found in the sketch, divided by a completeness factor fitted on the train split.
4. **Two sketch versions** (`summary.tsv` holds the second):
   - (a) all CHM13 k-mers;
   - (b) minus every k-mer in any SILVA SSU/LSU sequence.

**Result.** Mean and 95th-percentile absolute error against the mapping baseline, on
the held-out split:

| Scale (size) | (a) all CHM13: MAE / q95 | (b) minus SILVA: MAE / q95 |
|---|---|---|
| 1/500 (36 MB) | 0.021 / 0.077 | 0.015 / 0.071 |
| 1/1000 (18 MB) | 0.028 / 0.098 | 0.032 / 0.172 |
| 1/2000 (9 MB) | 0.036 / 0.096 | 0.052 / 0.229 |
| 1/4000 (4.5 MB) | 0.052 / 0.153 | 0.059 / 0.282 |

What we learned:

- **rRNA hits CHM13.** CHM13 contains the human rDNA arrays, and universally conserved
  rRNA k-mers match microbial rRNA. Before (b), metatranscriptome runs, which are rich
  in rRNA, scored 46–72% "human" while mapping said under 5%.
- **Satellites in host-depleted deposits.** In deposits that were host-depleted before
  upload (urine PRJNA385350, vaginal PRJNA208535), many remaining reads are human
  satellite repeats, `(GGAAT)n` HSATII/III. The sketch counts them as human, but
  minimap2 `-x sr` (which skips highly repetitive minimizers) mostly doesn't map them.
  The baseline under-calls exactly where the sketch over-calls, so "error" here is
  partly a baseline artifact.
- **Small sketches are noisy.** At scale 1/4000 a run yields only about 100 sketched
  read k-mers. Removing SILVA k-mers also shifted the fitted completeness factor a lot
  between scales (0.86 at 1/500, 0.49 at 1/4000), which points to noise and baseline
  problems rather than a stable calibration.

**Decision.** We did **not** ship a host fraction in v1. A sketch small enough to embed
(≤ 5 MB) gives held-out errors of 0.05–0.06 on average and up to 0.15–0.28 at the 95th
percentile, and the baseline itself is unreliable on satellite-rich runs. Better options
to try next (#19):

- a sketch of human-specific multi-copy k-mers (Alu, L1, satellites), with per-read
  rather than per-k-mer calls;
- Bowtie2 or Hostile as the baseline, since they handle repeats;
- reporting the satellite fraction separately, because "host-depleted but
  satellite-rich" is itself a useful flag.

The sketch tool (`examples/sketch_fasta.rs`) and this experiment are kept.
