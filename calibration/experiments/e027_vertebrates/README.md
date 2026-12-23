# E027: does the rule hold on non-human vertebrates? (benchmark batch 4) (#75)

**Question.** Only 60 of 1,831 benchmark runs were clearly from non-human vertebrates.
Before widening the survey to them, how does 0.2.0 score there, unchanged?

**The batch.** 719 runs from 59 studies, all held out.

- **Scope** (`scope.sql`). SRA runs whose source or organism says metagenome, with a
  vertebrate host by sample metadata, NCBI taxonomy names and keywords.
- **Picks** (`pick_studies.py`). Five host groups (rodent, livestock, bird, fish, other) by
  archive label, in CRC32 order. Archive metadata only: these runs had no verdicts.
- **Top-up.** The first 50 studies gave 25 amplicon, 7 shotgun and 4 RNA studies, because
  many WGS and RNA labels were wrong. 35 more WGS- and RNA-labeled studies were picked in
  the same order, before anything was scored.
- **Labels and review.** Same pipeline as batches 1-3; decisions in `benchmark/README.md`.
- **Order of work.** Picks, scoring script and labels were each committed before scoring.

**Result** (`run.py`; `runs.tsv`, `by_*.tsv`, `bootstrap.tsv`).

| | Runs | Studies | Correct |
|---|---|---|---|
| **All** | 719 | 59 | **0.962** (study bootstrap 95% CI 0.922-0.990) |
| amplicon | 330 | 28 | 0.997 |
| shotgun | 288 | 24 | 0.986 |
| metatranscriptome | 96 | 8 | 0.771 |
| low-info | 5 | 2 | 1.000 |

- **By host:** bird 0.992, other 0.979, fish 0.968, livestock 0.958, rodent 0.923.
- **Tiers:** `clear` covers 97.8% of runs and is wrong for 2.8% (CI 0.4-6.6%). It holds 20
  of the 27 errors.
- **Doubtful labels** (`labels.py`). 0.957 without the 7 studies whose Methods and archive
  metadata conflict; 0.987 on the 43 studies with high-confidence labels only.
- **Errors.** 22 of 27 are metatranscriptomes. 12 are one mouse study (PRJNA863388, a
  medium-confidence label: the paper doesn't say which of its accessions holds the RNA),
  and 5 are poly-A libraries of rumen ciliates (PRJNA777442), which carry little bacterial RNA.

**Label errors.**

- All 120 mislabeled runs (10 studies) are flagged. Every one is an amplicon library
  labeled WGS, WGA or RNA-Seq, and every flag of that kind is right (120 of 120).
- The other 26 flags are false, 18 of them RNA-Seq runs called shotgun.
- Of the studies picked for a WGS or WGA label whose Methods allowed a label, 6 of 29 are
  amplicon. For RNA labels it is 4 of 12. These are small samples, balanced across host
  groups and limited to studies with open-access Methods, so they aren't rates for SRA.

**Limits.** Every run is Illumina. Host-tissue RNA-Seq, isolates and host genomes were left
out because the benchmark has no class for them (#47), but the wider survey will meet them.

**Decision.** Close to batch 3 (0.936), so run the wider survey (E028).
