# E005: The v1 decision rule

**Question.** Can explicit thresholds on a few features tell shotgun, amplicon, mixed,
metatranscriptome and low-info runs apart? This is issue #8.

**Method.** `decide.py` applies the rules in order: low-info, metatranscriptome by LSU,
amplicon, metatranscriptome by strand, mixed, shotgun. Each verdict carries the reason
that decided it. We searched a grid over the three main thresholds on the train split,
counting errors (`grid_train.tsv`):

- amplicon fraction: 0.4–0.8;
- mixed fraction: 0.04–0.15;
- LSU fraction: 0.01–0.05.

From the best region we chose amplicon ≥ 0.5, mixed ≥ 0.1 and LSU ≥ 0.02 (the LSU
threshold made no difference between 0.015 and 0.05), and wrote them to
`thresholds.toml`. Then we scored both splits once (`scores.md`, `verdicts.tsv`,
`errors.tsv`).

**Result.** 455/457 train and 166/171 held-out runs are correct. All known archive
mislabels are flagged. `benchmark/RESULTS.md` has the confusion matrices and explains
every error.

Three steps of the analysis changed the rule:

- **Strand.** Before reads at the common start were excluded, the strand test called
  the six mixed runs metatranscriptomes, because amplicon reads all start on one strand.
- **Rule order.** With the amplicon rule first, one RNA run that was half SSU rRNA came
  out as amplicon. Checking LSU first fixed it: amplicons have no LSU-only reads.
- **N runs.** An anchor of `NNNNNNNNNNNN` (reads with N runs) briefly counted as an
  amplicon start. Anchors now skip k-mers with N.

**Decisions.**

- Ship the rule rather than a trained model: it is 6 ordered checks, it explains itself,
  and its errors are understood.
- Unstranded, rRNA-depleted metatranscriptomes are the known gap (#18).
