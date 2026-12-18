# Benchmark

Public sequencing runs whose true library type is known from evidence other than the
archive's own label. The benchmark is used to tune seqsniff's signals and thresholds
(`train` split) and to score them (`heldout` split).

**Status (2026-12-18):** 628 runs from 30 studies. Every label has evidence, either a
verbatim quote from the study's Methods or an inspection rule. The Methods labels were
proposed by a model and reviewed by an agent, and still need a human spot-check (see
"Provenance").

## Files

| File | What it is |
|---|---|
| `candidates.tsv` | Studies considered, why, and any primary DOI given by hand |
| `evidence/<study>.md` | Evidence dossier per study: ENA run groups, and sentences from PMC Open Access papers that name the accession (with Methods keyword sentences) |
| `proposals/<study>.json` | Labeling rules proposed from each dossier, with a verbatim quote and the reason |
| `rules.tsv` | The accepted rules: study, run filter, assay, target, split, evidence, quote, who verified it |
| `labels.tsv` | Rules expanded to runs, with the ENA metadata at build time |
| `RESULTS.md` | Scores of the v1 decision rule, with every error explained |
| `features.tsv` | `labels.tsv` plus the features of the first 3,000 reads of each run |

## Classes

| Class | Meaning | How the truth was decided |
|---|---|---|
| `shotgun` | Random-fragment DNA library (Illumina, Ion Torrent, BGI/MGI, ONT) | The study's Methods |
| `metatranscriptome` | Random-primed or fragmented community RNA (cDNA) | The study's Methods |
| `amplicon` | A PCR-amplified marker gene, sequenced directly; `target` names the gene and region where the Methods do | The study's Methods |
| `mixed` | A shotgun run with a substantial share of amplicon reads | Inspection (six PRJNA208535 NovaSeq runs with 10–57% ITS reads) |
| `low-info` | Near-empty or adapter-dimer runs that can't be classified | Any run with fewer than 1,000 reads in the archive, whatever assay was attempted (`methods_assay` keeps it), or a run whose reads are adapter dimers (inspection) |

Mixed runs are too few for a held-out score. In-silico mixtures of benchmark reads at
known fractions are used to score the mixed-library signal instead.

## How it was built

1. **Candidates.** We picked studies (`candidates.tsv`) to cover the classes and
   platforms, and to include known or suspected mislabels. Sources were the seed probe,
   ENA searches by platform and strategy (gut metagenomes on 454, Ion Torrent, PacBio,
   ONT, BGI/DNBSEQ; metatranscriptomes; ITS), and studies whose titles contradict their
   `library_strategy`.
2. **Evidence.** `seqsniff-cal-evidence` builds a dossier per study:
   - the ENA run groups (strategy, selection, instrument, layout, organism) with example
     sample aliases;
   - every PMC Open Access sentence that names the accession, from the PMC OA BioC
     corpus in cdsci-lake, exported by `calibration/scripts/lake_pmc_evidence.py`.
     Papers with a deposit-style sentence are probably the data's own paper, and their
     Methods keyword sentences are included;
   - the papers Europe PMC links to the accession, plus open full text where available.
3. **Proposals.** `calibration/scripts/propose_labels.py` gives each dossier to a
   model (`claude-opus-5-5`, prompt in `calibration/scripts/label_prompt.md`). The model
   proposes run filters over ENA fields, an assay and target for each, and the single
   quote that supports it, or leaves runs unresolved. The prompt tells it to prefer no
   label over a wrong one, and not to trust the archive's `library_strategy` unless the
   Methods back it.
4. **Review and checks.** Every quote must appear verbatim in the dossier
   (`seqsniff-cal-benchmark check`, run in CI). An agent reviewed every proposal, and
   inspection rules were added for `mixed` and `low-info`.
5. **Expansion.** `seqsniff-cal-benchmark build` expands each rule to at most
   `max_runs` matching runs. The sample is seeded (sorted by CRC32 of the accession), and
   a run takes the first rule that matches it. `seqsniff-cal-benchmark probe` adds
   features. Reads come from NCBI via `fastq-dump` (ENA was refusing connections when
   this was built; see E001).

## Splits

The split is by study, so a study's runs are all train or all held out. Nine studies are
held out:

- PRJEB6070
- PRJNA903474
- PRJNA716119
- PRJNA758208
- PRJNA1131598
- PRJNA1320699
- PRJNA608629
- PRJNA395230
- PRJNA1118035

Together they cover shotgun (HiSeq, BGISEQ, low-biomass NovaSeq), metatranscriptome,
16S (V4, V3–V4, V1–V2, PacBio full-length), ITS1, blanks, and a WGS-labeled amplicon
study.

| assay | train | held-out |
|---|---|---|
| amplicon | 186 | 90 |
| shotgun | 203 | 51 |
| metatranscriptome | 24 | 15 |
| low-info | 38 | 15 |
| mixed | 6 | 0 |

Platforms: Illumina 471, Ion Torrent 45, ONT 42, PacBio 30, BGISEQ 27, 454 12.

Archive mislabels in the benchmark:

- 15 amplicon runs labeled WGS (PRJNA1320699);
- 15 amplicon and 15 shotgun runs labeled OTHER;
- 6 mixed runs labeled WGS;
- low-info runs labeled as whatever assay they were meant to be.

The benchmark has no shotgun runs labeled AMPLICON yet.

## Provenance and limitations

- Methods labels come from model proposals, checked by machine (the quotes) and by an
  agent, not yet by a person. `verified` says which applies to each rule. Spot-checks
  should begin with the `(medium)` rules in `rules.tsv`.
- Low-info truth for blanks rests on the archive's read count, which is independent of
  seqsniff's features. Adapter-dimer runs were judged by looking at the reads, which is
  close to what the `dimer_frac` feature measures.
- Studies without an open-access paper were left out. That biases the benchmark toward
  well-documented studies.
- Dossier sentences are short excerpts from PMC Open Access articles, each under its own
  license. Each dossier names its source articles.
