# E026: the Microbiome Repo survey again, with seqsniff 0.2.1

**Question.** Across the same 981,889 catalog runs as E013, how often do the reads
contradict the archive's label under the rule evaluated in E025?

**Why again.** E013 used 0.1.0, which scored about 80% on studies newly labeled from this
corpus (E015). Its 6.6% flag rate includes known false positives, so it isn't cited.

**Status.** Started 2026-12-23. No results yet.

**Restarted 2026-12-23 with 0.2.1.** 0.2.1 decides exactly as 0.2.0 does (identical output on
203 runs, 46 of them re-sampled) and adds `--slices`: every feature of every sample,
including the second slice and the first 3,000 reads of re-sampled runs. Verdicts,
`p_stable` and tiers can be recalculated from `slices.parquet`, and other classifiers can
be trained on it, without the reads (which aren't kept). The 0.2.0 partial run stays in
`olm-2026-12-23-v0.2.0/` as a reproducibility check.

**Restarted on 0.3.1, 2026-12-24.** 0.3.1 fetches about 1 MB per run where `fastq-dump` sometimes fetched
gigabytes (E032), so redoing the 150 finished chunks costs hours, and the whole survey is one version.
It has the priming check (E031) and saves base counts by read cycle. The chunks made with 0.2.1 and 0.2.2 are
in `superseded-0.2/`. Earlier notes here about 0.2.x describe those.

**Finished on 0.3.2.** `finish.sh` waits for the survey, then rereads the only runs the ITS2 fix (#86) can change and
replaces their verdicts (`scripts/refresh_its2.py`). In the first 165 chunks that was 108 runs, and 106 changed from
RNA to ITS2 amplicon.

**What differs from E013.**

- **Version:** 0.2.1, the rule scored on batch 3 (E025). The binary is pinned.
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
stay outside git, in `/data/davsean/seqsniff-corpus/olm-2026-12-23-v0.2.1/` on onclappc02.
