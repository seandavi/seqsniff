# E010: seqsniff vs PARTIE vs the archive label

**Question.** How does seqsniff compare with PARTIE (Torres et al., *Bioinformatics*
2017), the established amplicon-vs-shotgun classifier for SRA runs, and with the
archive's own label?

**Method.**

- **Why not rerun PARTIE.** It needs four bowtie2 databases (16S, phage, prokaryotes
  at 7.3 GB, human) that are hosted only on edwards.sdsu.edu, which didn't respond on
  2026-12-18.
- **Its published calls instead.** PARTIE publishes its calls for about 2.4 M SRA runs
  (`SRA_Metagenome_Types.tsv`, SRA snapshot of 2020-09-25; repository commit
  `5186aafe`), each computed from 10,000 reads of the run. `run.py` fetches that file
  and keeps the benchmark runs it covers (`calls.tsv`).
- **Task.** PARTIE's own two-way task: amplicon vs WGS, where WGS includes
  metatranscriptomes as PARTIE defines it. Runs whose truth is mixed or low-info are
  tabulated separately; PARTIE has no such classes.
- **Classifiers.**
  - archive `library_strategy` (AMPLICON; WGS or RNA-Seq count as WGS; anything else
    makes no claim);
  - PARTIE's call (AMPLICON, WGS, OTHER, NO DATA);
  - seqsniff's verdict from E005 (amplicon; shotgun or metatranscriptome count as WGS).

**Result.** 260 of the 628 benchmark runs have a PARTIE call. 231 of them (15
studies) are amplicon, shotgun or metatranscriptome (`summary.tsv`):

| Split | Runs (studies) | Archive label | PARTIE | seqsniff |
|---|---|---|---|---|
| held-out | 67 (4) | 67 (1.00) | 63 (0.94) | 67 (1.00) |
| train | 164 (11) | 164 (1.00) | 130 (0.79) | 164 (1.00) |
| all | 231 (15) | 231 (1.00) | 193 (0.84) | 231 (1.00) |

- **Where PARTIE goes wrong** (`partie_confusion.tsv`):
  - amplicon recall is 0.97, but WGS recall is 0.73;
  - metatranscriptomes come out OTHER (13: PRJNA398089, PRJNA716119) or AMPLICON (8:
    PRJNA642723, rRNA-rich and stranded);
  - shotgun runs come out OTHER (11: PRJNA870099's synDNA-spiked runs, PRJNA820119,
    PRJNA385350's high-host urine) or AMPLICON (2);
  - 3 runs had no data in 2020.
- **Low-info runs.** PARTIE calls the 29 blanks and near-empty runs it covers WGS (13),
  AMPLICON (13) or OTHER (3). seqsniff calls all 29 low-info (`mixed_lowinfo.tsv`).
- **The archive label is perfect on this subset.** PARTIE's snapshot dates from 2020,
  and the benchmark's mislabeled studies (PRJNA1320699 16S-as-WGS, the PRJNA208535
  ITS-in-WGS runs, the PRJNA1074773 blanks) are later deposits or aren't in it. So this
  subset can't show the label errors seqsniff is built to catch. It compares the two
  read-based classifiers only.
- **seqsniff's known weakness is hidden here.** The 5 held-out PRJNA716119
  metatranscriptomes that seqsniff calls shotgun (its only held-out errors, E005) count
  as correct, because PARTIE's task puts metatranscriptomes under WGS.
- **Not a like-for-like sample.** PARTIE saw 10,000 reads per run, years earlier;
  seqsniff saw the first 3,000. Most of the 231 runs (164) are in seqsniff's train
  split. The held-out row is the fair one, and it is small (67 runs, 4 studies).

**Decisions.**

- Report PARTIE from its published calls, and say so.
- If its databases come back online, rerun it on the same 3,000-read samples, which
  would also cover the post-2020 studies.
- The archive-label comparison belongs on the full benchmark (E005: all 21 mislabels
  flagged), not on this subset.
