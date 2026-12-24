# Benchmark

Public sequencing runs whose true library type is known from evidence other than the
archive's own label. The benchmark is used to tune seqsniff's signals and thresholds
(`train` split) and to score them (`heldout` split).

**Status (2026-12-24):** 3,115 runs from 205 studies:

- 628 runs from 30 studies (2026-12-18);
- 340 runs from 24 studies picked from the corpus run (E013 batch 1, below);
- 362 runs from 27 studies in **batch 2**, all held out (E021);
- 501 runs from 27 studies in **batch 3**, all held out and never used for tuning: the
  clean evaluation set for the preprint (E025);
- 719 runs from 59 studies in **batch 4**, non-human vertebrates, all held out (E027);
- 565 runs from 38 studies in **batch 5**, RNA and libraries that could pass for it, all held out (E031). Every label has evidence, either a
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

## E013 additions (2026-12-21)

**Picked from the corpus, not by hand.** The 43 studies came from the E013 candidate set
by `calibration/experiments/e013_corpus/pick_studies.py`: per stratum (RNA labels called
DNA, DNA labels called RNA, `GENOMIC` sources, label flags, PARTIE disagreements, mixed,
low-info, LSU near the threshold, background, and one each for SOLiD, ONT and DNBSEQ),
in CRC32 order.

**Labeled blind.** The dossiers and the proposing model never see seqsniff's verdicts.
Their PMC export is in `/data/davsean/seqsniff-ref/pmc-e013` (`SEQSNIFF_PMC`).

**Agent review of the 36 proposed rules (claude-code, 2026-12-21).**

- **Rejected (6):**
  - Isolate genomes: PRJEB49206 *B. longum*, PRJNA698223 *E. coli*, PRJEB22207
    *Klebsiella*. The Methods are clear, but a single-genome library isn't one of the
    benchmark's classes, and calling it shotgun would hide what #47 wants to detect.
    These are kept as #47 negative-control candidates.
  - PRJNA828357: a plasma virome made by random amplification of DNA and RNA, which fits
    no class.
  - PRJNA782492 (both rules): DNA and RNA libraries on the same instrument with the
    same sample aliases, so the archive label is the only discriminator, which the
    labeling prompt forbids. **High value for a human look:** seqsniff calls its
    RNA-Seq runs shotgun, so it's either a swapped deposit or #18's blind spot.
- **Narrowed (1):** PRJNA947616 `*` → `scientific_name~human gut metagenome;sample_alias~_ST\d+$`,
  stool only. The study also has blood-culture isolates and controls.
- **Checked against metadata (1):** PRJNA573821's runs are 2×150 bp, the paper's DNA
  read length (RNA was 100 bp). Kept as shotgun.
- **Accepted (29):** the rest, as proposed. Medium-confidence rules say so in
  `verified`.

**Flagged for a human check: labels the reads contradict.** Their labels stand as the
Methods give them, and scores include them. Dropping runs only because seqsniff disagrees
would inflate the score.

- **PRJNA528960, HiSeq 2500 `shotgun`.** Library names `WMS-…`, WGS/RANDOM, 2×101.
  But 9 of 12 runs have about 10% SSU and 9% LSU rRNA reads.
- **PRJNA400628, HiSeq 2500 and X Ten `shotgun`.** Up to 36% SSU and 15% LSU.

Mapping these runs' reads to SILVA LSU puts the rRNA in bacteria (Bacteroidales,
Lachnospirales, Peptostreptococcales), not eukaryotes. That's 3–6% of reads by mapping,
about 4× what bacterial DNA can carry.

**Update (E019, E020):** the rRNA-rich reads are at the start of these runs. A slice from
inside each run decides shotgun, as the Methods say, and in PRJNA400628 the rRNA share
and even the read length change within a run. So the labels are probably right, and the
runs' first reads aren't representative (several libraries or read groups per run).
They stay flagged for a human check, but as a sampling problem, not a label problem.

## E013 batch 2: clean held-out (2026-12-21)

**Picked and labeled after E016–E020.** 43 studies, by `pick_studies.py --batch 2`:
same strata and order as batch 1, excluding batch 1. Every study is held out, and no
design decision uses them. Their dossiers' PMC export is in
`/data/davsean/seqsniff-ref/pmc-e013b2`.

**Agent review of the 36 proposed rules (claude-code, 2026-12-21).**

- **Rejected (5):**
  - Viromes made by random amplification of total nucleic acid, DNA and RNA together
    (PRJNA387903, PRJNA961962, PRJNA526981). Same reasoning as PRJNA828357 in batch 1.
  - PRJNA493096's HeLa RNA runs: cell-line RNA, not a community. Kept as a #47 host-RNA
    candidate.
  - PRJEB34042: RNA libraries enriched by hybrid capture.
- **Narrowed (1):** PRJNA1056444 → `sample_alias~_shotgun$`. The proposal split on
  archive strategy alone; the aliases separate shotgun from capture runs and from the
  negative-control blanks.
- **Accepted (30):** 31 rules in all, from 27 studies, once the near-empty runs are
  counted; medium confidence is noted in `verified`.

## E013 batch 3: clean held-out (2026-12-21)

**Picked and labeled after E023–E024.** 43 studies, by `pick_studies.py --batch 3`:
same strata and order as batches 1 and 2, excluding both. Every study is held out, and no
design decision uses them. Their dossiers' PMC export is in
`/data/davsean/seqsniff-ref/pmc-e013b3`.

**Agent review of the 51 proposed rules (claude-code, 2026-12-21).**

- **Rejected (7 rules / 5 studies):**
  - Viromes made by random amplification of total nucleic acid, DNA and RNA together
    (PRJNA494633, PRJNA804384 NetoVIR, PRJNA1210680). Same reasoning as batches 1–2.
  - PRJNA922183: FFPE tumor tissue RNA (host tumor RNA-seq, not microbial community)
    and host-subtracted FFPE tumor DNA. Kept as #47 negative-control candidates.
  - PRJNA1241481: SeqCap EZ hybrid-capture targeted metagenomics.
- **Narrowed / adjusted (2 rules):**
  - PRJEB30796: rejected the mixed MiSeq rule (18/32 runs were phi-29 MDA amplified) and
    kept the non-MDA HiSeq 2500 Nextera XT phage shotgun rule.
  - PRJNA1247491: narrowed to `sample_alias~^AGM` (the 90 Nextera XT shallow shotgun runs).
- **Accepted (43):** 43 rules in all, from 27 studies, 501 runs (128 amplicon, 7 low-info,
  60 metatranscriptome, 306 shotgun); medium confidence is noted in `verified`.

## Batch 4: non-human vertebrates, held out (2026-12-23)

85 studies picked by `calibration/experiments/e027_vertebrates/pick_studies.py` (50, then
35 more WGS- and RNA-labeled ones before any scoring). PMC exports are in
`/data/davsean/seqsniff-ref/pmc-e027` and `pmc-e027t`.

**Agent review of the 67 proposed rules (claude-code, 2026-12-23), blind to the reads.**

- **Rejected (7):**
  - genomes, not communities: PRJNA616250 (*E. coli* isolates), PRJNA913581's PacBio rule
    (sorted protists), PRJNA1274953 (salmon pool-seq). #47 candidates;
  - phi29-amplified DNA, as in batch 3: PRJNA777442's single-cell genomes, PRJNA1290322;
  - out of scope: PRJEB39631 (its human runs), PRJNA837707's seawater rule.
- **Narrowed (3):** negative, water and mock controls removed from PRJNA1162705,
  PRJNA669652 and PRJEB38343.
- **Accepted (60 rules, 59 studies).** Seven name a different instrument or organism in the
  Methods than in the archive; `verified` says so.
- **No rule proposed:** mostly thin dossiers, and host-tissue RNA-Seq filed as metagenomic
  (PRJNA720177, PRJNA1021964, PRJNA762113).

## Batch 5: RNA, and what could pass for it, held out (2026-12-24)

64 studies picked by `calibration/experiments/e031_priming/pick_studies.py`. PMC export:
`/data/davsean/seqsniff-ref/pmc-e031`. Batches 3 and 4 informed the priming signal's cutoffs, so
for RNA they are development data now.

**Agent review of the 68 proposed rules (claude-code, 2026-12-24), blind to the reads.**

- **Rejected (17):** hybrid capture (PRJEB31303, PRJNA609714); phi29-amplified DNA and rules resting on
  archive labels (PRJNA950968); assays only an archive label tells apart (PRJNA1069244, two rules each of
  PRJNA754443 and PRJNA984334); an isolate (PRJEB48101); and expression studies of animal
  tissue or a single pathogen (PRJDB12578, PRJNA703833, PRJNA816878, PRJNA775628's RNA).
- **Dropped (2):** PRJNA1401852, whose long-read runs have no FASTQ at ENA.
- **Narrowed (1):** blanks removed from PRJEB64278.
- **Corrected (1):** a PRJNA754443 quote the model had altered; the quote check caught it.
- **Accepted:** 49 rules, 38 studies.

## Splits

The split is by study, so a study's runs are all train or all held out. Of the E013
additions, every third study in CRC32 order is held out (`picked_studies.tsv`). The nine
original held-out studies are:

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
