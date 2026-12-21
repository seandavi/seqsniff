# E019: Verdict stability (`p_stable`) and adaptive depth (#60)

**Question.**

- **What `p_stable` is.** Each threshold in the rule compares a read fraction (k of n)
  with a cut-off. Under a Beta(k+1, n−k+1) posterior, the chance a comparison keeps its
  outcome with unlimited reads is a Beta tail. `p_stable` is the product over the
  comparisons the rule evaluated.
- **The questions.** Does `p_stable` say when a verdict would change with more reads?
  And does adaptive depth pay off: re-sampling at 10k reads when `p_stable` < 0.95?

**Method.**

- **Three runs of the Rust CLI** on the cached 10k-read heads of all 968 benchmark runs:
  `-n 3000 --adaptive-reads 0` (v1 depth), `-n 3000` (adaptive, the new default) and
  `-n 10000 --adaptive-reads 0`. The first 3,000 reads of a 10k head are the 3k sample.
- **Near-empty rule.** Applied afterwards from the archive read count (local files carry
  none), identically in each arm.
- **Outputs.** `runs.tsv`, `calibration.tsv` and `summary.tsv`.

**Result.**

| Arm | Correct (968) | Held-out (267) | Runs re-sampled at 10k | CLI time |
|---|---|---|---|---|
| 3k only | 920 | 260 | 0 | 14.3 s |
| 3k + adaptive | **921** | 260 | 15 | 15.1 s |
| 10k for every run | 918 | 260 | 902 | 43.0 s |

- **Few runs are near a threshold.** 22 of 968 (2.3%) have `p_stable` < 0.95 at 3k;
  15 of them could be re-sampled deeper (the rest have fewer than 10k spots).
- **Adaptive depth gains one run for 5% more time.** SRR9637797, total RNA with LSU at
  1.9%, goes from amplicon to metatranscriptome. Re-sampling every run at 10k is worse
  (918) and takes 3× as long, as E012 found.

**Calibration: does p_stable at 3k predict the 10k verdict?**

| `p_stable` at 3k | Runs | Same verdict at 10k | Error rate at 3k |
|---|---|---|---|
| 0.5–0.8 | 14 | 0.93 | 0.21 |
| 0.8–0.95 | 8 | 1.00 | 0.13 |
| 0.95–0.99 | 6 | 0.83 | 0.50 |
| ≥ 0.99 | 940 | 0.985 | 0.044 |

- **It's conservative where it's low.** Runs rated 0.5–0.8 kept their verdict 93% of
  the time. Two reasons: the comparisons are multiplied as if independent, and 10k reads
  aren't unlimited.
- **It's too confident on runs whose head isn't representative.** 14 runs at ≥ 0.99
  changed at 10k:
  - **PRJNA400628 (12 runs).** LSU goes from 0% in the first 3k reads to 6–29% by 10k,
    and in one run the read length changes partway (151 → 101 bp). These look like
    several libraries deposited under one accession, DNA first. That probably explains
    why their reads contradicted the shotgun label (the study is flagged for a human
    check; `benchmark/README.md`).
  - **PRJNA1195215 (2 runs).** LSU drops from 3.6% to 1.1% at 10k.

  The binomial model assumes the head is a random sample of the run. When reads are
  ordered by library, flow-cell region or sub-run, the real variance is larger.
- **It flags risk, but most errors aren't sampling.** Runs below 0.95 are wrong 18% of
  the time, against 4.4% for confident runs. But 41 of the 48 errors (3k) have
  `p_stable` ≥ 0.99: label conflicts, missing signals (#18, #47) and inputs unlike
  training. Those need the other tiers.

**Decisions.**

- **Ship `p_stable`** as an output column, with adaptive depth on by default:
  `--adaptive-reads 10000`, `confidence.min_p_stable = 0.95`. It's cheap, it fixes a real
  case, and its meaning is narrow and stated: stability against sampling noise,
  assuming a representative head.
- **Next: a head-vs-middle consistency check** (`fastq-dump -N` slices are cheap, E006).
  Runs whose head and middle disagree on a deciding fraction become `conflicting`. This
  catches the PRJNA400628 kind that `p_stable` can't.
