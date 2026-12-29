# E037: an alignment-based check of library type, and how good it is (pilot)

**Question.** seqsniff judges a run from 3,000 reads and k-mer sketches. Can standard aligners, full references and many more reads
give a second answer that is good enough to score it on a random sample of the archive, including runs with no paper?

**Design, fixed 2026-12-26 before any benchmark run was aligned.** The cutoffs come from how the libraries are made, not from a
fit. They were chosen by someone who already knew seqsniff's features on this benchmark, so the pilot is not a blind test.
Code is debugged on survey runs outside the benchmark. The pilot is then run once.

- **Runs.** One per study and library type in the benchmark (lowest `md5("e037" + run)`, at least 1,000 reads): 131 shotgun, 67 amplicon,
  38 metatranscriptome, 1 mixed. The truth is the benchmark's label, from the paper.
- **Reads.** Read 1 of up to 100,000 spots, starting halfway into the run and never before spot 3,001. seqsniff used spots
  1-3,000 and 3,000 from a quarter of the way in, so nothing is reused except in runs of under 12,000 spots. For long-read platforms, up to 10,000
  spots. Reads under 50 bases are dropped.
- **rRNA.** SortMeRNA 8.0.2, its default database (SILVA and Rfam), best hit, E <= 1e-5. Each hit gives gene (SSU, LSU),
  position along the gene and strand.
- **Host splicing.** minimap2 2.31 (`splice:sr`; `splice` for long reads) to the genome of the host or its closest relative on hand
  (human, mouse, rat, cow, pig, chicken, zebrafish), human if unknown. A spliced read has a gap of 70 bases to 500 kb with a splice signal,
  15 aligned bases on each side, mapping quality of at least 20, and mismatches in at most 2% of aligned bases (10% for long reads).
- **Pile-up, needing no reference.** 1,000 reads against 10,000 others (minimap2): the share that overlap at least 10% of the
  others over half their length.

**Call.** The first that holds:

| Order | Condition | Call |
|---|---|---|
| 1 | Under 500 usable reads | undetermined |
| 2 | At least 2% of non-rRNA host reads spliced, across at least 20 distinct introns | RNA |
| 3 | SSU in at least 50% of reads, and *focused* | amplicon |
| 4 | Pile-up share at least 50%, SSU under 50% | amplicon |
| 5 | SSU in 5% to 50%, and focused | mixed |
| 6 | rRNA in at least 20% of reads, SSU not focused | RNA |
| 7 | At least 100 rRNA reads, at least 95% on one strand | RNA |
| 8 | rRNA in under 1% of reads, pile-up share under 10% | shotgun |
| 9 | Anything else | undetermined |

*Focused* means any of: at least 60% of SSU reads start in the best two windows of a tenth of the gene; 90% of
aligned bases fall in half of the gene or less (a fragmented amplicon); or at least half of the SSU reads each cover 70% of the gene (full length).

**Changed during debugging, before any benchmark run was aligned** (on 17 survey runs outside the benchmark):

- Rule 2 asked for 500 host reads and 20 spliced reads. A mouse gut DNA run had 2% "spliced" reads, most of them mismatched reads in a few
  satellite repeats. It now asks for close matches and 20 distinct introns, which also makes the minimum of 500 unnecessary.
- The pile-up and mixed rules swapped places: an ITS amplicon with 18S at its ends was called mixed.

**What it can't show, known in advance.** Whether 16S was copied from DNA or RNA. Unstranded, rRNA-depleted bacterial RNA, which
rule 8 will call shotgun. RNA and DNA in one library.

**What we do with it, also fixed in advance.** For each class: the share of runs it settles, and of those, the share that match the paper
(95% bootstrap interval where there are at least 10 studies).

- **Use it for a class** in the main check if at least 95% of its settled calls of that class are right, and it settles at least
  70% of the runs truly of that class.
- **Otherwise** that class needs papers in the main check, and alignment is reported only as support.
- seqsniff's verdicts on the same runs are joined last, for a side-by-side comparison.
- No cutoff is changed after the pilot. If one is clearly wrong, it is reported, and any new version needs new runs.

## Result (2026-12-26)

236 of the 237 runs. SortMeRNA was still working on SRR30922985 (zebrafish RNA) after 40 minutes; it counts as not settled below.

| Class | Runs | Called this, of which right | Precision (95% CI) | Found | Meets the bar (95% right, 70% found)? |
|---|---|---|---|---|---|
| shotgun | 131 | 100 of 100 | 1.000 | 0.763 | **yes** |
| amplicon | 67 | 67 of 74 | 0.905 (0.836-0.960) | 1.000 | **no**: too many false calls |
| metatranscriptome | 38 | 24 of 25 | 0.960 (0.880-1.000) | 0.632 | **no**: finds too few |

- **Alignment settles 200 of 237 runs and is right on 191 (0.955).** seqsniff calls all 237 and is right on 226 (0.954); on the 200 it is right on 192.
  Alignment is not a better judge than seqsniff here.
- **They fail differently.** They agree on 187 runs, and 186 of those are right. The other is a real mixture (SRR32535881, 58% SSU here).
- **By rule:** focused SSU, 64 of 65 (the 65th is that mixture). Host splicing, 10 of 10. High rRNA, 11 of 11. Strand, 3 of 4. The
  reference-free pile-up is what fails: 3 of 9. It fires on shotgun runs dominated by a few sequences.
- **Not settled:** 21 shotgun and 11 RNA runs have moderate rRNA (shotgun median 1.1%, RNA 3.9%) and no other sign. Four shotgun runs have reads
  under 50 bases.

**Read this before citing it.**

- seqsniff was developed on this benchmark, so 0.954 is not a held-out score, and agreement on new data may be less reliable than 186 of 187.
- **One fix came after a first scoring.** ENA's read count is doubled for many paired ERR runs, so 17 runs were read from their last spot and
  had one read. The spot count now comes from the run itself, and only those 17 were rerun. No cutoff changed. Before the
  fix, alignment settled 184 runs and was right on 175.
- The counts by rule were looked at after the fact. Using only the focused-SSU rule for amplicons looks better, but that needs new runs to test.
- The benchmark has one mixed run here, so nothing is known about mixtures.

**What it means for the main check.** By the bar set in advance, alignment alone can stand for shotgun calls only. Amplicon and RNA calls
need papers too.
