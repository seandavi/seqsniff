# E006: Is the head of a run representative?

**Question.** seqsniff reads only the first 3,000 reads of each run. If files are
ordered in a way that relates to content (sorted, filtered, or with odd tile-edge reads
at the start), the head would be a biased sample (issue #23).

**Method.** NCBI's `fastq-dump -N start -X end` reads any slice of a run and fetches
only the blobs that cover it, so a slice from the middle costs about the same as the
head. We took up to 3 runs per study and platform (90 runs from 29 studies) among
benchmark runs with at least 30,000 spots. For each, we read 3,000 spots from the head,
from the middle (spot count / 2) and from the tail (the last 3,000), and computed v1
features and verdicts for each slice (`slices.tsv`). Each middle and tail slice was
compared with its head (`compare.tsv`, `summary.tsv`).

**Result.**

| | middle vs head | tail vs head |
|---|---|---|
| verdict changed | 0 / 90 | 0 / 90 |
| `amplicon_read_frac`, median / 95th pct. abs. difference | 0.001 / 0.013 | 0.001 / 0.015 |
| `rrna_ssu_frac` | 0.001 / 0.011 | 0.001 / 0.024 |
| `rrna_lsu_frac` | 0 / 0.003 | 0 / 0.005 |
| `uniq20_frac` | 0.003 / 0.025 | 0.003 / 0.030 |
| `dup_read_frac` | 0.005 / 0.043 | 0.007 / 0.064 |
| `kmer_shared_frac` | 0.004 / 0.034 | 0.003 / 0.032 |

- **Verdicts.** No verdict changed, for shotgun (80 slice comparisons), amplicon (88)
  or metatranscriptome (12), across Illumina, Ion Torrent, 454, PacBio, ONT and BGISEQ.
- **Largest shifts.** An ITS/16S amplicon run (SRR23476962: amplicon fraction 0.51 at
  the head, 0.60 at the tail) and a shotgun run whose head had more duplicates
  (SRR26982364: 7.8% vs 0.2% at the tail). Neither crossed a threshold.
- **Limits.** NCBI's spot order is the submitter's order, the same order ENA's FASTQ
  files follow, so this tests the file order seqsniff actually reads. Runs with under
  30,000 spots were not tested: for those, 3,000 reads are already a large share of the
  run.

**Decisions.** Reading the head is representative enough for the verdicts. A
`--slice middle` option for `--source sra` is cheap to add if a case turns up where it
matters. Until then it isn't built.
