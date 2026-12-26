# E035: are runs labeled RNA-Seq and called amplicon mislabeled in bulk?

**Status: provisional.** Rerun `run.sh`, then `manuscript/build.py`, when the ENA retry of E034 has finished. The
evidence check (last section) hasn't been done.

**Question.** In the first vertebrate survey (E028 part 1, scanned in E034), 85,936 runs labeled `RNA-Seq` are called
`amplicon`. That is the largest group of label disagreements. Is it bulk mislabeling, or a seqsniff blind spot?

**Method.** `run.sh` groups those runs by study, runs `seqsniff crosscheck`, and searches each study's title and abstract, and its
RNA-Seq experiments' titles, designs and protocols (omicidx), for words about marker genes, DNA extraction and RNA.
NCBI writes experiment titles such as "RNA-Seq of human stool" from the label itself, so those phrases are removed first.
A study is *study-wide* if it has at least 5 readable RNA-Seq-labeled runs and at least 80% are called amplicon. Both cutoffs are
crosscheck's.

**Result.**

- **It is study-wide:** 84,514 of the 85,936 runs (98%) are in 1,505 such studies. The largest study has 2,621 runs, and
  175 studies with 100 or more hold about half (44,466).
- **The reads look like 16S PCR products:** 97.8% of the runs have at least half their reads from SSU rRNA, and in 95.9% fewer than
  20% of read starts are distinct.
- **The studies mostly agree with the reads.** Of the runs in study-wide studies:

  | Study's text | Studies | Runs | Share |
  |---|---|---|---|
  | Names a marker gene or amplicons | 927 | 58,121 | 68.8% |
  | No marker gene, but DNA extraction | 88 | 6,223 | 7.4% |
  | RNA only | 57 | 1,781 | 2.1% |
  | None of these | 433 | 18,389 | 21.8% |

- **Crosscheck** puts 84,852 runs (98.7%) in groups that agree on amplicon. This rules out scattered errors. It can't
  tell a mislabeled study from a miscalled one.
- **Likely errors by seqsniff:** 386 runs in 45 studies have mostly distinct read starts (at least 60%) and few known primers
  (under 30% of reads), which doesn't fit PCR. Not all are errors: SRP498850 (134 of them) describes a 16S study. SRP578485 and SRP697789
  are single-cell RNA-Seq, called amplicon because of their rRNA.

**Read this before citing it.**

- The text search is a keyword match, not a reading of the paper. A marker-gene word can refer to another assay in the same study.
- Reads can't show whether 16S was amplified from DNA or from cDNA. The verdict is right for both; the label is wrong only for DNA.
- NCBI's own records were checked for three of the largest studies, and they do say `RNA-Seq`.
- This covers one kind of disagreement in one survey. It says nothing about the others. In the Microbiome Repo catalog
  (E026), only 576 of the RNA-Seq-labeled runs are called amplicon.

**Evidence check.** Planned in the issue linked from the pull request, to be done by agents. Until then these are candidates, not confirmed mislabels.
