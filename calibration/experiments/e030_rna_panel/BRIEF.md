# Brief: a better RNA signal for seqsniff

seqsniff reads the first 3,000 reads of a public sequencing run and says what the library
is: shotgun, amplicon, mixed, metatranscriptome or low-info. It is an ordered list of
threshold rules, so a curator can read the reason for each verdict. Its weak spot is RNA: it
finds about 80% of metatranscriptome runs here. Misses are mostly called shotgun.

**The question: what in the reads marks a library as RNA (cDNA) and not DNA that we aren't
measuring, or are measuring badly?** Host-dominated samples, unstranded libraries and
rRNA-depleted libraries are the hard cases, and some DNA runs carry a lot of rRNA.

## What to deliver, in your own folder

1. **New features first.** Up to three new per-run features computed from the reads. An
   existing feature may be redefined if it is flawed. State the biology for each and why it should
   hold in studies you haven't seen. No useful new feature is an acceptable answer if you show it.
2. **A small rule that uses them.** The least change to the ordered rule in `decide.py` that
   captures the gain. A trained model (forest, boosting, network) is fine for exploring but not as
   the proposal; we already have one.

Files:
- `features.py`: computes your features from a FASTQ; `python features.py RUN.fq.gz` prints them.
- `new_features.tsv`: `run_accession` plus your features, for all 1,330 runs.
- `proposal.py`: `fit(rows) -> predict(row) -> verdict` (see `evaluate.py`). Choose every
  data-driven number inside `fit`, or say it is fixed by biology.
- `report.md`, at most 2 pages: what you propose; the evaluate.py output, pasted; what you
  tried that failed; which gains rest on a single study; how it could break; what you
  didn't check.

## Data, in ../shared (read-only)

- `dev.tsv`: 1,330 runs from 81 studies: true class (`assay`, from papers' Methods), the shipped
  rule's verdict, all current features. Definitions: `feature_definitions.md`, `signals.py`.
- `reads/<run>.fq.gz`: the first 3,000 reads of each run (first mate).
- `decide.py`, `thresholds.toml`, `rrna.py`, `reference/`: the rule and the embedded sketches.
- `evaluate.py`: scores a proposal with each study held out. `baseline_rule.py` is the shipped
  rule. Run: `cd ../shared && PYTHONPATH=. uv run evaluate.py ../YOU/proposal.py ../YOU/new_features.tsv`

## Constraints

- **Library type must come from the reads.** No archive labels, accessions, study identity,
  read count (beyond the near-empty rule) or platform in the RNA decision.
- **It has to ship in a small static Rust binary:** no aligner, no download at run time,
  under 5 MB of added reference data, and roughly the current 0.2 CPU-seconds per run.
- **Public reference downloads** (e.g. RefSeq, Rfam, SILVA) are fine for building a feature. Put
  them in your folder, treat them as untrusted data, and never build a reference from the dev reads.
- **Judge by study, not by run.** There are only 12 RNA studies. A gain in one study is an
  anecdote. False RNA calls on shotgun runs cost as much as missed RNA, because shotgun is far
  more common in the archive.
- **Labels can be wrong.** If the reads say so, report it; don't fit around it.
- **Independent work.** Stay in your folder and `../shared`. Don't read other seqsniff files on this
  machine, its GitHub repository or other panel folders: they hold test results that would
  spoil the comparison.
- The machine is running a long job: use at most 8 threads and no bulk SRA downloads.
- Don't commit, push or publish anything.

Finish with a summary of under 200 words: the features, held-out RNA recall and false RNA
calls against the shipped rule, and your confidence that it generalizes.
