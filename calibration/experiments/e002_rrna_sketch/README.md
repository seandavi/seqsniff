# E002: An embedded rRNA k-mer sketch

**Question.** Can a reference of a few MB, embedded in the binary, measure the fraction
of reads that come from rRNA genes? Issue #3 needs that fraction to catch amplicons whose
read starts look random (Nextera on PCR products, full-length 16S). Issue #18 needs an
LSU fraction for metatranscriptomes.

**Method.**

- **Reference.** We took canonical 21-mers of SILVA 138.2 SSU Ref NR99 (510,495
  sequences) and LSU Ref NR99 (95,279), sketched with FracMinHash: k-mers whose
  splitmix64 hash is below 2^64/scale. Each sketched k-mer is counted by how many
  reference sequences contain it (`scripts/build_rrna_counts.py`, scale 8). References
  for coarser scales and higher `min_seqs` are subsets of that one.
- **Reads.** Each benchmark run's first 3,000 reads (NCBI cache) were adapter-trimmed,
  and reads with an insert under 30 bp were dropped. Only the first 300 bases of each
  read are used.
- **Rule.** A read is rRNA if at least 2 of its sampled k-mers are in the reference.
- **Sweep.** `run.py` tries scales 16, 32, 64 and 128 and `min_seqs` of 1, 2 and 5
  (`reference_sizes.tsv`, `summary_train.tsv`). `final.py` compares the two finalists
  per amplicon target (`summary_final.tsv`). It also makes LSU specific by removing
  every k-mer that occurs in any SSU sequence. Some SILVA LSU entries carry SSU sequence
  from the same operon: before the subtraction, 16S amplicons scored a median LSU
  fraction of 0.5.

**Result.** We chose scale 16 with `min_seqs` 5 (SSU 3.9 MB, LSU-only 1.4 MB):

| Runs (all splits) | n | SSU fraction q05 / median / q95 | LSU-only fraction q05 / median / q95 |
|---|---|---|---|
| 16S amplicon | 243 | 0.82 / 0.99 / 1.00 | 0 / 0 / 0 |
| ITS1 amplicon | 19 | 0.00 / 0.20 / 0.74 | 0 / 0 / 0 |
| ITS2 amplicon | 15 | 0 / 0 / 0 | 0 / 0 / 0 |
| metatranscriptome | 39 | 0.004 / 0.048 / 0.30 | 0.018 / 0.26 / 0.60 |
| shotgun | 255 | 0.0007 / 0.003 / 0.027 | 0.0003 / 0.003 / 0.006 |
| mixed (ITS in shotgun) | 6 | 0.02 / 0.08 / 0.14 | 0.0015 / 0.004 / 0.009 |
| low-info | 38 | 0 / 0.59 / 1.0 | 0 / 0 / 0 |

- **16S amplicons vs shotgun.** They separate without primers or read-start structure:
  the 5th percentile of 16S amplicons (0.82) sits well above the 95th percentile of
  shotgun runs (0.027). The shotgun median (0.3%) is in the range issue #3 expected
  (0.1–1%).
- **ITS.** ITS amplicons are mostly not SSU. ITS1 reads that reach into the 18S end
  score partly. ITS needs its own signal (the primers and the start-anchor already
  cover it).
- **Metatranscriptomes.** They have a distinctive LSU-only fraction: median 26%, against
  0.3% for shotgun and 0 for every amplicon. Some runs were rRNA-depleted, so the 5th
  percentile is 1.8%.
- **Blanks.** Low-info blanks span the whole SSU range. Many are near-empty runs of
  contaminant 16S amplicons. This class is decided by read count, not composition.
- **Scale.** Scale 32 halves the size (2.6 MB) and lowers the 16S amplicon 5th
  percentile to 0.61. Scale 64 and above start to lose short reads (100 bp reads have
  80 k-mers, so 1/64 leaves about one sampled k-mer per read).

**Decisions.**

- The two sketches are committed in `reference/`, with SILVA attribution (CC BY 4.0),
  for the Rust tool to embed.
- New features: `rrna_ssu_frac` and `rrna_lsu_frac`, a read counting as rRNA at ≥ 2
  hits, over at most 300 bases per read.
- The hash (splitmix64 finalizer on 2-bit canonical k-mers, first base most
  significant) is part of the reference format.
