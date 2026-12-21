# E016: Skip the start-anchor tag for long reads and very short reads

**Question.** E015 traced two error families to the anchor tag (reads that carry the
run's most common start 12-mer count as amplicon reads):

- ONT runs, whose reads start with adapters and barcodes;
- 35–50 bp runs (SOLiD, plasma cfDNA, clinical mNGS), where a non-repeat 12-mer sits in
  10–20% of reads.

Should the tag only apply within a read-length band?

**Method.**

- **Counterfactual.** `run.py` recomputes every benchmark run's features from the cached
  reads with the anchor tag off (`noanchor.tsv`).
- **Variants.** It then scores variants that use that no-anchor `amplicon_read_frac`
  outside a band of median read length: `shipped` (always tag), `skip_long` (> 1,000
  bp), `skip_short` (< 60 bp), `skip_long_and_short`, and `never`. Rule and thresholds are
  unchanged (`scores.tsv`, `changes.tsv`).
- **Why these bands.** 60 and 1,000 bp were set before scoring, not tuned. The result
  doesn't hinge on them: every verdict is the same for a lower cut anywhere from 51 to
  70 bp and an upper cut anywhere from 919 to 1,612 bp. The runs whose verdicts change
  have medians of 35–50 bp and 1,613–4,255 bp; those inside the ranges (58–59 bp;
  1,486–1,500 bp, long-read amplicons) score the same with or without the anchor.

**Result (accuracy).**

| Origin | Split | shipped | skip_long | skip_short | skip_long_and_short | never |
|---|---|---|---|---|---|---|
| E013 | held-out | 0.833 | 0.833 | 0.938 | **0.938** | 0.938 |
| E013 | train | 0.791 | 0.840 | 0.791 | **0.840** | 0.852 |
| v1 | held-out | 0.971 | 0.971 | 0.971 | **0.971** | 0.971 |
| v1 | train | 0.996 | 0.996 | 0.996 | **0.996** | 0.934 |

- **`skip_long_and_short` fixes 22 runs and breaks none:**
  - PRJEB47445 (ONT): 11 runs;
  - PRJEB23292 (SOLiD): 6;
  - PRJNA705546 (cfDNA): 3;
  - PRJEB22207 (ONT) and PRJEB60557 (50 bp mNGS): 1 each.

  The original benchmark's ONT and PacBio amplicons don't depend on the anchor; primers
  and the SSU sketch catch them.
- **`never` (no anchor tag at all) is wrong.** It breaks amplicons whose primers were
  trimmed and whose reads the SSU sketch misses (PRJNA1283282, PRJNA932855,
  PRJNA955917: 28 runs).
  That's the case the anchor exists for.

**Caveat: the held-out gain isn't clean.** The short-read half of the gate was
motivated by errors in held-out studies (PRJEB23292, PRJNA705546, PRJEB60557; seen in
E015). The long-read half was motivated by train studies only (PRJEB47445, PRJEB22207).
A fresh held-out batch is needed before quoting a held-out score for this rule.

**Also fixed: a deterministic anchor.** Python took the most common 12-mer with ties
broken by insertion order, which follows set iteration and so the per-process hash
seed. Rust breaks ties to the smallest 12-mer. Python now does the same, and Rust and
Python agree on every feature, `anchor_kmer` included (`just parity`). Before, 175
`anchor_kmer` values changed between two Python runs of the same reads, and
`anchor_tandem` differed from Rust on 3 runs. All of them were below the 0.01 tagging
threshold, so no verdict changed.

**Decision.** Ship the gate: `ANCHOR_READ_LEN = (60, 1000)` in `signals.py` and
`signals.rs`. The verdicts after the change, from `benchmark/features.tsv` regenerated
with the new code, are in `after/`, and they're the benchmark test's fixture now.
