# E026: the Microbiome Repo survey again, with seqsniff 0.2.0

**Question.** Across the same 981,889 catalog runs as E013, how often do the reads
contradict the archive's label under the rule evaluated in E025?

**Why again.** E013 used 0.1.0, which scored about 80% on studies newly labeled from this
corpus (E015). Its 6.6% flag rate includes known false positives, so it isn't cited.

**Status.** Started 2026-12-23. No results yet.

**What differs from E013.**

- **Version:** 0.2.0, the rule scored on batch 3 (E025). The binary is pinned.
- **Second slice:** each run is also decided on 3,000 reads from inside the run
  (`middle_verdict`, on by default with `--source sra`), so the confidence tiers can be
  assigned. That roughly doubles the fetches: 640 random runs took 158 s at 64
  concurrent fetches, about 243 a minute, so expect about 2.7 days.
- **Access-denied runs** (dbGaP) no longer count as an outage in `corpus_run.py`.
- **Same catalog snapshot** (2026-12-19), so E013 and E026 differ only in the tool.

**How to read it.** The catalog holds no `AMPLICON`-labeled runs, so the survey can't show
shotgun data labeled as amplicon. A flag is a disagreement, not a proven mislabel. A rate
for the paper needs flagged and unflagged studies checked against their Methods.

**Reproduce:** `experiments/e026_corpus_v2/pipeline.sh ROOT` from `calibration/`. Outputs
stay outside git, in `/data/davsean/seqsniff-corpus/olm-2026-12-23-v0.2.0/` on onclappc02.
