# E004: Amplicon target and region

**Question.** For amplicon runs whose Methods name the marker and region, is seqsniff's
`target_call` consistent with them? This is issue #4.

**Method.** `target_call` uses three sources, in this order:

1. ITS or 18S primer names (`primer_target`), when the best primer is in at least 5% of
   reads;
2. otherwise the 16S region implied by where reads start on E. coli 16S coordinates.
   Exact 11-mers from the first 70 bases vote, in 10-base bins (200 bases for reads
   over 600 bp, past long-read adapters). A start window maps to the regions it is
   consistent with (`targets.REGION_STARTS`):
   - forward from 515 or 534 → `V4|V4-V5`;
   - reverse from 806 → `V3-V4|V4`;
   - long reads from the ends → `full-length`;
3. otherwise plain `16S` when at least half the reads are SSU rRNA.

Read 1 alone shows one end of the amplicon, so the call is a set of regions. A call is
`consistent` if the Methods' region is in that set. `run.py` tabulates `calls.tsv` over
the 277 amplicon runs that have a target.

**Result.**

| Result | Runs |
|---|---|
| consistent | 242 |
| gene only (`16S`, no region) | 9 |
| no call | 23 |
| wrong | 3 |

- **16S.** All 16S calls name the right gene. A region is consistent for 242 of 252 16S
  runs, across Illumina V4 (trimmed EMP primers, and primers with N spacers), V3–V4,
  V1–V2, V1–V3, Ion Torrent V4, 454 V1–V3, and PacBio and ONT full-length. The 9 gene-only
  calls are 454 and HiSeq V1–V3/V3–V4 runs whose starts didn't cluster enough (fewer
  than 5% of reads at one start).
- **ITS1.** It is right in 9 of 19 runs. Three PRJNA395230 runs are called ITS2: their
  reverse reads start with the ITS2 primer, which is the reverse complement of ITS3 and
  ends the ITS1 amplicon. Seven PRJNA932855 runs had their primers removed, which leaves
  nothing to name.
- **Trichuris ITS2.** The 15 ONT runs (PRJNA1283282) get no call: a nematode marker
  with no primer in the table and no SSU hit.

**Decisions.**

- Report the region as a set, from read 1 only. Reading the start of read 2 too would
  narrow V1–V2 vs V1–V3 and V4 vs V4–V5, at the cost of a second range request. That's
  a candidate for later.
- Unknown markers stay `amplicon` with an empty target. The assay call doesn't depend
  on naming the marker.
