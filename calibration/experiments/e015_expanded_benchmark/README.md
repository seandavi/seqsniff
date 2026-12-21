# E015: The v1 rule on the expanded benchmark

**Question.** How does seqsniff 0.1.0, with thresholds unchanged, score on the 24
studies newly labeled from the corpus (E013)? Those studies were picked by stratum from
where 0.1.0, PARTIE and the archive disagree, so they're harder than the original set
by design.

**Method.** `run.py` applies the shipped `thresholds.toml` (Python `decide`, which
matches the Rust CLI) to `benchmark/features.tsv` (968 runs) and scores each origin and
split separately. Nothing is tuned.

**Result.**

| Origin | Split | Runs | Studies | Correct | Accuracy |
|---|---|---|---|---|---|
| v1 (original) | train | 457 | 21 | 455 | 0.996 |
| v1 (original) | held-out | 171 | 9 | 166 | 0.971 |
| E013 | train | 244 | 16 | 193 | 0.791 |
| E013 | held-out | 96 | 8 | 80 | 0.833 |

**Error families** (`errors.tsv`; feature medians per group from `benchmark/features.tsv`):

1. **ONT adapters read as an amplicon anchor.**
   - Studies: PRJEB47445 (12 MinION runs: 9 amplicon, 3 mixed) and PRJEB22207.
   - Cause: half the reads share a start 12-mer (`GTTACGTATTGC…`, ONT adapter sequence),
     so the anchor tag counts them as amplicon reads. Adapters are trimmed only for
     Illumina.
2. **Very short reads.**
   - Studies: PRJEB23292 (SOLiD, 35 bp; 6 mixed) and PRJNA705546 (plasma cfDNA, 43 bp;
     3 mixed).
   - Cause: a non-repeat anchor holds 12–19% of reads. Nothing that short was in the
     original benchmark.
3. **rRNA-rich "DNA".**
   - PRJNA528960 and PRJNA400628 (14 runs called metatranscriptome or mixed): the labels
     are flagged for a human check (`benchmark/README.md`). The reads have far more
     bacterial rRNA than DNA can carry.
   - PRJNA1195215 (3 runs) and PRJEB13870 (1 run): LSU at 2.8–3.6%, just over the 2%
     threshold. They're more like noise at 3k reads (E012).
4. **Unstranded RNA with rRNA removed (#18).**
   - Studies: PRJNA922078 (held out, 3 runs; NEBNext Ultra II non-directional) and
     PRJNA687136 (12 runs; SARS-CoV-2 nasopharyngeal "meta-transcriptome", host-rich).
   - Cause: LSU at 0.5–0.8%, balanced strands. PRJNA687136 has very high
     `kmer_shared_frac` (median 0.91): a host-rich RNA library repeats a lot.
5. **Total RNA with no rRNA removal.**
   - Study: PRJNA540900 (1 run), with 74% SSU and LSU at 1.9%, just under the
     threshold.
   - Cause: the SSU tag makes it amplicon, because the amplicon check doesn't ask whether
     LSU is also substantial.
6. **Host-rich clinical DNA.**
   - Study: PRJEB60557 (3 runs, 50 bp mNGS): 10% SSU, called mixed.

**What it means.**

- The 0.1.0 rule was tuned on a benchmark without ONT, short reads, host-rich clinical
  libraries or RNA without rRNA removal. Its 97% held-out score doesn't carry over to
  those.
- Fixing families 1 and 2 doesn't need a new signal. They need read preparation: trim
  or skip platform adapters, and don't trust a start anchor in very short reads.
- Families 4 to 6 overlap #18 and #47: RNA-ness and host content.
- Re-tuning is next, on the 968-run train split, scored on both held-out sets.
