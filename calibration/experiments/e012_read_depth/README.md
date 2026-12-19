# E012: Read depth: do more reads change the verdict, and what do they cost?

**Question.** seqsniff samples the first 3,000 reads of a run. Would 10k, 30k or 100k
reads give better verdicts, and what would the extra reads cost in time?

**Method.** `run.py` runs the Rust CLI on all 628 benchmark runs from NCBI
(`--source sra -j 64`, with the benchmark's ENA metadata passed via `--meta`) at 3k,
10k, 30k and 100k reads. It records wall and CPU time (including `fastq-dump`) for each
depth and compares verdicts with the truth and with the 3k default. Host: onclappc02
(64 cores), 2026-12-19. Outputs: `verdicts_<n>.tsv`, `summary.tsv`, `changes.tsv` and
`timing.tsv`.

**Result.**

| Reads | Correct (of 628) | Held-out (of 171) | Verdicts changed vs 3k | p95 change in `amplicon_frac` | Runs/min (`-j 64`) | CPU s/run |
|---|---|---|---|---|---|---|
| 3,000 | 621 | 166 | — | — | 707 | 0.36 |
| 10,000 | 622 | 167 | 1 | 0.008 | 381 | 0.97 |
| 30,000 | 622 | 167 | 1 | 0.008 | 144 | 2.99 |
| 100,000 | 622 | 167 | 1 | 0.009 | 55 | 9.83 |

- **Depth barely matters.** One run changes verdict: held-out metatranscriptome
  SRR14039888 (PRJNA716119). Its LSU rRNA fraction is 1.9% at 3k reads and 2.8% at
  10k, which crosses the metatranscriptome threshold. The run sits on the threshold, so
  sampling noise decides it; 3k vs 10k reads is not a systematic gain. Its 4 sibling runs,
  also unstranded and rRNA-depleted, stay wrong at every depth. Beyond 10k nothing changes except one
  secondary 16S region call (SRR5342487, V3–V5 → V4; the primary call stays V3–V4).
- **Fetch errors.** None at any depth.
- **Cost grows almost linearly with depth.** CPU per run goes from 0.36 s to 9.8 s.
  Throughput falls from 707 to 55 runs a minute, with NCBI transfer and parsing
  dominating.

**Decision.** Keep the 3,000-read default. That's where the thresholds were
calibrated, and it's 2× faster than 10k for one extra correct run, 13× faster than
100k. The rest of the metatranscriptome errors need a better signal, not more reads
(#18). Corpus runs (#22) use 3,000 reads.
