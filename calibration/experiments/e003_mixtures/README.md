# E003: Recovering the amplicon share of a mixed library

**Question.** Issue #5 calls a shotgun run with amplicon reads inside it `mixed`, and
reports the amplicon fraction to ±10%. Does `amplicon_read_frac` measure that fraction?
Only six real mixed runs are known, so we built mixtures with known fractions.

**Method.**

- **Backgrounds.** We took 20 train-split Illumina shotgun runs, two per study.
- **Donors.** Each was mixed with reads from one train-split amplicon run of five
  protocols:
  - 16S V4 with the primers removed (EMP, PRJEB11419);
  - 16S V4 with primer and N spacer (PRJNA911205);
  - 16S V3–V4 with the primer kept (PRJNA208535);
  - ITS1 with the primers removed (PRJNA932855);
  - full-length 16S (PacBio, PRJNA1027760).
- **Fractions.** 0, 2, 5, 10, 20, 30, 50 and 70% of 3,000 reads. Donor reads were
  truncated to the background's read length.
- **Features.** v1 features on each mixture (800 mixtures).

`amplicon_read_frac` is the share of informative reads that meet any of these:

1. a known primer starts in the first 70 bases;
2. the read starts on E. coli 16S coordinates within 5 bases of the run's most common
   start, if that start holds at least 1% of reads;
3. the read is an SSU rRNA read (E002 sketch);
4. the read carries the run's anchor 12-mer in its first 70 bases, if the anchor is in
   at least 1% of reads and isn't a tandem repeat.

**Result.** The median estimate for each true fraction (`summary.tsv`).
778 of the 800 estimates are within ±0.05 of the truth. The other 22 involve four
backgrounds: SRR32535843 reads high (below), and SRR27920351, SRR5535727 and SRR5535733
read up to 0.19 low in 8 mixtures with V3–V4 or ITS1 donors:

| Donor | 0 | 0.02 | 0.05 | 0.1 | 0.2 | 0.3 | 0.5 | 0.7 |
|---|---|---|---|---|---|---|---|---|
| 16S V3–V4, primer kept | 0.003 | 0.023 | 0.052 | 0.102 | 0.199 | 0.297 | 0.495 | 0.691 |
| 16S V4, primer + spacer | 0.003 | 0.023 | 0.053 | 0.103 | 0.203 | 0.302 | 0.502 | 0.701 |
| 16S V4, primer trimmed (EMP) | 0.003 | 0.023 | 0.053 | 0.102 | 0.201 | 0.300 | 0.498 | 0.696 |
| 16S full-length (PacBio) | 0.003 | 0.023 | 0.053 | 0.103 | 0.203 | 0.302 | 0.501 | 0.700 |
| ITS1, primer trimmed | 0.003 | 0.023 | 0.053 | 0.102 | 0.201 | 0.300 | 0.498 | 0.695 |

- **Bias.** The estimate is the true fraction plus a background of about 0.3%, for every
  protocol, well inside the ±10% the issue asks for.
- **What each tag catches.** Each tag covers a protocol the others miss:
  - before the anchor tag, trimmed-primer ITS1 was invisible (0.3% at every fraction);
  - before the SSU tag, V3–V4 reads truncated to 150 bp were under-counted by 40%.
- **Tandem repeats.** Before tandem-repeat anchors were excluded, two urine shotgun runs
  (PRJNA385350) scored 0.26 with no amplicon added. Their anchor was the human
  satellite repeat `TCCATTCCATTC`, which is host DNA, not amplicon.
- **The worst background.** The highest pure background, SRR32535843 at 0.091, is a
  PRJNA208535 NovaSeq shotgun run from the same sequencing as the six known mixed runs.
  It may carry ITS reads itself.

**Decisions.** `amplicon_read_frac` (with `anchor_tandem` recorded) is the mixed-library
fraction. The decision rule (#8) sets the `mixed` threshold on the real benchmark.
