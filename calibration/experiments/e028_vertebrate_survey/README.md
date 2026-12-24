# E028: the survey, widened to vertebrate microbiomes (#22, #75)

**Question.** Across vertebrate microbiome runs in SRA, human and not, how often do the
reads contradict the archive's label, in both directions?

**Status.** Queued 2026-12-23 behind E026. No results yet.

**Runs** (`prepare.sql`): 1,162,584 that the Microbiome Repo catalog (E026) doesn't cover.

| Group | Not labeled amplicon (all) | Labeled amplicon (up to 5 per study and platform) |
|---|---|---|
| human | 390,612 | 56,625 |
| other vertebrate | 454,858 | 105,883 |
| body site or generic organism name, no host given | 154,606 | not run |

- **Why sample the amplicon label:** label errors mostly cover whole studies, and all of them
  would be about 3.6M runs. This is the first survey data that can show shotgun
  data labeled as amplicon.
- **Order is random** (a salted md5 of the accession), so a partial run is a fair sample.
- **Same tool as E026:** the pinned 0.2.1 binary, two slices per run with all their features saved
  (`slices.parquet`), NCBI. At E026's
  rate, about 2-3 days.

**Reading the results.** Report the no-host group separately; some of it is
environmental. Weight amplicon-labeled runs by study. The groups include host-tissue
RNA-Seq, isolates and host genomes filed as metagenomic, which 0.2.0 can't recognize (#47).
Flags aren't confirmed mislabels: in E025 and E027, WGS, WGA or RNA-Seq called amplicon
was right in 132 of 134 flags, and other kinds of flag were almost all wrong.

**Version.** Both parts run on 0.2.2, which also saves base counts by read cycle (E030). The run
folders keep the name `v0.2.1` they were set up with; `manifest.json` has the version used.

## Part 2: every amplicon-labeled run (`prepare_part2.sql`)

3,454,694 more runs (1,991,453 human, 1,463,241 other vertebrate), so that every run in SRA
labeled as a human or other vertebrate microbiome gets a verdict: about 5.3M with E026 and
part 1. It runs last, in random order, with the same binary. Its outputs are in
`vertebrates-amplicon-v0.2.1/`. At about 375 runs a minute it takes about 6.5 days, plus the
ENA retry for runs NCBI hasn't mirrored.
