# E040: use read-start diversity before calling RNA or mixed (#96)

**Question.** Does asking "do the reads all start in the same few places?" stop amplicons from being called RNA or
`mixed`, without losing real RNA or mixtures?

**Design, fixed before scoring.**

- **Test for repetitive starts**, three versions: U: `uniq20_frac` < u. UK: U and `kmer_shared_frac` >= k.
  E: lowest base entropy at any single read cycle 1-15 < e.
- **Where it applies,** two versions. *Gate:* a run with repetitive starts that reaches the LSU or `mixed` verdict is called
  `amplicon` instead. *First:* a run with repetitive starts is `amplicon` right after the low-info checks.
- **Cutoffs** come from the train split only: the middle of the widest range that changes no correct train verdict.
- **Pick** the version with the fewest correct verdicts lost over all batches; ties go to *gate* (it changes less), then to fewer features.
- **#92, separately:** `uniq20_frac` >= 0.6 and `primer_any_frac` < 0.1 blocks the amplicon step.
- **Not a clean test.** Every batch has been used before, and the problem was found in the surveys. The benchmark can show harm here, but hardly
  benefit. Benefit needs the new environmental labels (#96, step 2).

## Result (2026-12-28)

**Picked: gate, U.** A run that reaches the LSU or `mixed` verdict with `uniq20_frac` < 0.22 is called `amplicon`.

| Where | Test | Safe on train up to | Cutoff | Changed | Correct verdicts lost | Errors fixed |
|---|---|---|---|---|---|---|
| **gate** | **U** | 0.44 | **0.22** | 5 | **0** | 3 |
| gate | UK (k 0.7) | 0.66 | 0.33 | 7 | 3 | 3 |
| gate | E | 0.61 | 0.30 | 13 | 9 | 1 |
| first | U | 0.09 | 0.04 | 0 | 0 | 0 |
| first | UK (k 0.7) | 0.48 | 0.24 | 3 | 0 | 3 |
| first | E | none | - | 0 | 0 | 0 |

- **Lowest-cycle entropy doesn't help:** it loses 9 RNA runs of one study (PRJNA1088854). So no new feature is needed.
- **The margin is narrow above the cutoff.** Over all batches, correct verdicts lost are 0 up to 0.25, 1 at 0.30, 4 at 0.35 and 17 at 0.44. The train
  split alone suggested 0.44 was safe.
- **#92's idea fails:** it would block 21 real amplicon runs (2 studies) and one shotgun run called amplicon, and no RNA run.

**In the surveys** (`survey.py`; 12,324,053 runs with a verdict, final tables): 408,614 verdicts change.

| | 0.3.2 | With the check |
|---|---|---|
| Disagree with the archive's label | 1,165,967 (9.5%) | 782,435 (6.3%) |
| human and vertebrate | 6.6% | 5.9% |
| not vertebrate | 12.5% | 7.3% |
| no host given | 6.6% | 2.9% |

Moving the cutoff between 0.15 and 0.30 moves the overall rate between 6.6% and 6.2% (`survey_cutoffs.tsv`).

**What this doesn't show.** Fewer disagreements isn't the same as more correct verdicts: the check moves runs toward `amplicon`, the commonest label.
The benchmark has only 3 runs it fixes. 7,312 changed runs have an RNA source or an RNA-Seq label; some could be real RNA. The new
environmental labels (step 2) have to settle both. The shipped rule stays 0.3.2 until then.
