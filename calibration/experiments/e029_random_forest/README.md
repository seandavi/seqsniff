# E029: would a random forest on the same features do better than the rule?

**Question.** A reviewer may ask for a trained classifier. On the features seqsniff already
saves, how does one compare with the ordered rule?

**Method** (`run.py`). scikit-learn random forest, 500 trees, default settings, no tuning,
studies weighted equally within class. 39 numeric features: 38 of the tool's own,
and the archive's read count, which the rule also uses. Trained on the 1,330 runs (81 studies)
labeled before batch 3, the same runs that informed the rule. Tested on batches 3 and 4.

**Result** (`scores.tsv`).

| | Runs | Rule | Forest | Forest - rule (95% CI, resampling studies) |
|---|---|---|---|---|
| batch 3 | 501 | 0.936 | 0.958 | +0.022 (-0.020 to +0.063) |
| batch 4 | 719 | 0.962 | 0.982 | +0.019 (+0.004 to +0.038) |

- **The gain is mostly metatranscriptomes:** 0.70 to 0.87 in batch 3, 0.77 to 0.89 in batch 4.
  Amplicon and shotgun recall are about the same for both.
- **It isn't free:** 9 shotgun runs of one study (PRJNA188481) become metatranscriptomes.
- **Stable:** 0.954-0.960 and 0.981-0.982 over 10 seeds.

**Read this before preferring the forest.**

- **Neither batch has a truly mixed run,** so a wrong `mixed` call costs the rule and the forest is
  never tested on them. It saw only 6 in training, all from one study, and makes no `mixed`
  call in either batch. The rule's mixture signal was validated separately (E003).
- **Library size is among its top features** (`informative_reads`, `ena_read_count`,
  `reads_sampled`). Some of that is the low-info class, which is defined by read count; some may be
  habits of the training studies that won't carry over.
- **One look.** Batches 3 and 4 have now been used to compare two methods. If the forest
  is tuned or adopted, it needs a new held-out batch.

**What it means.** The features carry more RNA signal than the rule uses. The rule stays the
default because it gives a reason for each verdict. Two uses to consider: report the forest as a
baseline in the paper, and look at runs where the two disagree. The surveys save every
feature (`slices.parquet`), so either can be applied to them without the reads.

**A trap avoided.** The first run took every numeric column of the benchmark table, including
`fetch_s`, the download time, and ranked it fifth. The script now uses only the
tool's own feature list.
