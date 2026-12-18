# Benchmark results (v1 rule)

The v1 decision rule (`thresholds.toml`, `calibration/src/seqsniff_cal/decide.py`), applied
to the first 3,000 reads of each benchmark run. The thresholds were tuned on the train
split only (E005); the held-out split is 9 studies the tuning never saw. Regenerate
with `uv run python experiments/e005_decision/run.py` from `calibration/`.

**Held-out:** 166 of 171 runs correct. Every shotgun, amplicon and low-info run is
right; 5 of 15 metatranscriptome runs are called shotgun. **Label check:** all 21 known
archive mislabels (6 train, 15 held-out) are flagged.

## train: 457 runs, 455 correct

| truth \ verdict | shotgun | amplicon | mixed | metatranscriptome | low-info |
|---|---|---|---|---|---|
| shotgun | 203 | 0 | 0 | 0 | 0 |
| amplicon | 0 | 185 | 1 | 0 | 0 |
| mixed | 0 | 1 | 5 | 0 | 0 |
| metatranscriptome | 0 | 0 | 0 | 24 | 0 |
| low-info | 0 | 0 | 0 | 0 | 38 |

| class | runs | precision | recall |
|---|---|---|---|
| shotgun | 203 | 1.000 | 1.000 |
| amplicon | 186 | 0.995 | 0.995 |
| mixed | 6 | 0.833 | 0.833 |
| metatranscriptome | 24 | 1.000 | 1.000 |
| low-info | 38 | 1.000 | 1.000 |

Label check: 6/6 known mislabels flagged; 1/398 correct labels flagged.

## heldout: 171 runs, 166 correct

| truth \ verdict | shotgun | amplicon | metatranscriptome | low-info |
|---|---|---|---|---|
| shotgun | 51 | 0 | 0 | 0 |
| amplicon | 0 | 90 | 0 | 0 |
| metatranscriptome | 5 | 0 | 10 | 0 |
| low-info | 0 | 0 | 0 | 15 |

| class | runs | precision | recall |
|---|---|---|---|
| shotgun | 51 | 0.911 | 1.000 |
| amplicon | 90 | 1.000 | 1.000 |
| metatranscriptome | 15 | 1.000 | 0.667 |
| low-info | 15 | 1.000 | 1.000 |

Label check: 15/15 known mislabels flagged; 5/128 correct labels flagged.

## How the rule decides

Rules apply in order, and the first that matches gives the verdict and its reason:

1. `low-info` if any of these hold:
   - the archive lists fewer than 1,000 reads;
   - fewer than 100 reads could be sampled;
   - under half of the reads have an insert of at least 30 bp (adapter dimers).
2. `metatranscriptome` if at least 2% of reads are LSU-only rRNA (E002).
3. `amplicon` if at least 50% of reads look amplicon-derived (`amplicon_read_frac`,
   E003). The target comes from `target_call` (E004).
4. `metatranscriptome` if the 16S reads away from the run's common start lie on one
   strand (`|plus_frac − 0.5| × 2 ≥ 0.85`, at least 20 reads): a stranded RNA library.
5. `mixed` if at least 10% of reads look amplicon-derived.
6. Otherwise `shotgun`.

## Every error, explained

| Split | Run | Truth | Verdict | Why |
|---|---|---|---|---|
| held-out | SRR14039936, SRR14039888, SRR14039563, SRR14039784, SRR14039932 (PRJNA716119) | metatranscriptome | shotgun | These are rRNA-depleted and **unstranded**: LSU-only reads are 0.6–1.9%, under the 2% threshold, and their 16S reads are balanced across strands (0.31–0.60 plus). Nothing in the v1 signals separates such a library from DNA. The study's other 10 runs keep enough LSU rRNA (2.4–26.5%) and are called correctly. Issue #18 covers RNA-specific signals. |
| train | SRR32535881 (PRJNA208535) | mixed | amplicon | 59% of reads are ITS amplicon reads, which puts it over the 50% amplicon threshold. When a shotgun run is more than half amplicon, `mixed` vs `amplicon` is a matter of definition. The reported amplicon fraction (0.59) is the useful number either way. |
| train | SRR23640965 (PRJNA932855) | amplicon | mixed | 35% of reads carry long runs of N. The rest are an ITS1/16S amplicon whose primers were removed, and only 38% of reads are tagged amplicon-derived. A poor-quality run. |

## Notes

- **Low-info.** Blanks and near-empty runs are all `low-info` with a reason, and
  low-biomass shotgun runs (PRJNA1118035, held-out; up to 77% of reads with adapter
  read-through) stay `shotgun` (issue #6).
- **Mixed runs.** The six known mixed runs report amplicon fractions of 0.11–0.59, in
  line with the 10–57% ITS read share seen when they were found. In in-silico mixtures
  the fraction is accurate to about +0.3% (E003; issue #5).
- **Label check.** `label_check` flags a run when the archive's `library_strategy`
  claims something the verdict contradicts. WGS, AMPLICON and RNA-Seq make a claim;
  OTHER makes none. Flags on correct labels happen only when the verdict is wrong
  (6 runs above; issue #7).
- **PARTIE.** We did not run PARTIE. It needs whole-run downloads and its own databases,
  which didn't fit this calibration pass, so the comparison in #17 is still open.
