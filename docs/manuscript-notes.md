# Manuscript notes

Working notes for the seqsniff paper: what was built, what was measured and where the
numbers live. Every number below comes from a committed experiment
(`calibration/experiments/eNNN_*/`) or from `benchmark/RESULTS.md`, and the experiment
scripts regenerate them.

## The problem

Archive labels (`library_strategy`, `library_selection`, `library_layout`) are written
by submitters and are often wrong. In this benchmark alone:

- 15 runs of a study labeled WGS are 16S V4 amplicons (PRJNA1320699; Methods say MiSeq
  2×250 V4);
- six "WGS" vaginal NovaSeq runs carry 11–59% ITS amplicon reads (PRJNA208535);
- extraction and elution blanks labeled WGS are 96% adapter dimers (PRJNA1074773);
- a whole BGISEQ study is labeled PAIRED but only mate 2 was deposited (PRJNA758208,
  12 runs);
- 30 runs are labeled OTHER (no claim) and are amplicon or shotgun.

## The method in one paragraph

seqsniff reads the first 3,000 reads of a run, from one HTTP range request to ENA (or
`fastq-dump` from NCBI, or local files). It trims adapters, then tags each read as
amplicon-derived if any of these hold:

- a known primer starts in its first 70 bases;
- it starts where most reads start on E. coli 16S coordinates;
- it is SSU rRNA, by an embedded SILVA k-mer sketch;
- it carries the run's most common start 12-mer.

The share of tagged reads (`amplicon_read_frac`) decides amplicon (≥ 0.5) vs mixed
(≥ 0.1) vs shotgun. An LSU-only rRNA sketch, the strand of rRNA reads, and the share
of always-expressed bacterial small RNAs (tmRNA, 6S, RNase P, SRP; E018) flag
metatranscriptomes. Near-empty runs and adapter-dimer runs are low-info. The rules are
six ordered checks with explicit thresholds (`thresholds.toml`), and every verdict
carries its reason.

## Benchmark (`benchmark/`)

- **Size.** 628 runs from 30 studies, held out by study (9 studies, 171 runs).
  Platforms: Illumina, Ion Torrent, 454, PacBio, ONT and BGISEQ.
- **Labels.** Every label comes from the study's Methods, with a verbatim quote, or from
  an inspection rule (mixed; low-info: archive read count < 1,000 or adapter dimers).
- **How labels were made.** For each study we built an evidence dossier from:
  - ENA run groups;
  - PMC OA sentences that name the accession (cdsci-lake's PMC BioC corpus, 551
    mention sentences for 36 of 59 candidate studies);
  - Europe PMC full text.

  A model (`claude-opus-5-5`) proposed run filters with quotes. Every quote is checked
  verbatim against the dossier in CI, and an agent reviewed every proposal. Labels are
  still pending a human spot-check: `rules.tsv` marks the medium-confidence rules.

## Results

| | Result | Source |
|---|---|---|
| Held-out verdicts | 166/171 correct. Per class: shotgun P 0.91 / R 1.00 (51 runs); amplicon 1.00 / 1.00 (90); metatranscriptome 1.00 / 0.67 (15); low-info 1.00 / 1.00 (15). All 5 errors are unstranded, rRNA-depleted metatranscriptomes | E005, RESULTS.md |
| Train verdicts | 455/457 (one 59%-ITS mixed run called amplicon; one N-masked amplicon run called mixed) | E005 |
| Label check | All 21 known `library_strategy` mislabels flagged | E005 |
| Layout check | Catches the 12 PRJNA758208 PAIRED-with-one-mate runs; nothing else flagged | E007 |
| Mixed fraction | In 800 in-silico mixtures (5 amplicon protocols × 20 shotgun backgrounds × 0–70%), the estimate is the true fraction + ~0.3% | E003 |
| 16S region | Consistent with the Methods in 242/252 16S runs (V4, V3–V4, V1–V2, V1–V3, full-length; Illumina, Ion, 454, PacBio, ONT) | E004 |
| rRNA sketch | SILVA SSU (3.9 MB) / LSU-minus-SSU (1.4 MB) at 1/16: 16S amplicons ≥ 0.82 SSU vs shotgun ≤ 0.027; metatranscriptome LSU median 0.26 vs shotgun 0.003 | E002 |
| Expanded benchmark | On 24 studies added from the corpus (E013, picked where tools and labels disagree): 0.79 train / 0.83 held-out with v1 thresholds; errors from ONT adapters, very short reads, host-rich and unstranded RNA libraries | E015 |
| **Clean held-out (preprint headline)** | E013 batch 3 (501 runs, 27 studies, picked and labeled after E023/E024): accuracy **0.936** (study bootstrap 95% CI 0.885–0.976). The `clear` tier covers 87.6% of runs (CI 0.791–0.946) with a **4.8%** error rate (0.012–0.101), but still holds 21 of the 32 errors; the other tiers are wrong for 11 of 62 runs. Label flags: 12 of 42 are true mislabels (WGS called amplicon: 12 of 14). Amplicon and low-info recall 1.00, shotgun 0.954, metatranscriptome 0.700. Batch 2 (dev set after E023): accuracy 0.887, clear error rate 8.2% | E025 |
| Random priming (0.3.0) | On batch 5 (565 runs, 38 unseen studies, aimed at RNA and its look-alikes): RNA found 117 → 126 of 152, no false RNA call on 413 others, accuracy 0.931 → 0.947 (gain CI 0.000 to +0.048). Untested on random-primed DNA. Batches 3 and 4 informed its cutoffs, so their RNA numbers under 0.3.0 aren't held-out | E030, E031 |
| **WGS-labeled runs called RNA** | One random run from each of 3,973 WGS-labeled, DNA-source studies: 148 of 3,954 readable (3.7%) called RNA. Of the 44 with a paper that settles it: 22 RNA with no sign of DNA, 13 RNA + DNA, 8 DNA, 1 amplicon. Missed the 0.80 bar set in advance (0.50, CI 0.36-0.64); 0.80 (0.65-0.89) had RNA in them, a count chosen after seeing the data. Rule unchanged, which departs from the plan (it called for a fix) | E033 |
| **RNA-Seq-labeled runs called amplicon** | Vertebrate survey, provisional: 85,936 of 144,763 RNA-Seq-labeled runs. 98% are in 1,505 studies where the disagreement is study-wide; 69% of those runs are in studies whose text names a marker gene. 386 runs look like seqsniff errors (random read starts, few primers). Not yet checked against papers | E035 |
| Verdict stability | `p_stable` < 0.95 for 2.3% of runs; adaptive re-sampling at 10k: +1 run, +5% time. Runs it rates 0.5–0.8 keep their verdict at 10k 93% of the time; 41 of 48 errors have `p_stable` ≥ 0.99 (not sampling). It misses runs whose head isn't representative (multi-library runs) | E019 |
| Small-RNA signal | tmRNA/6S/RNase P/SRP read share (Rfam sketch, 2.2 MB): shotgun max 0.23%, amplicon 0; a 1% rule fixes 4 of 5 unstranded rRNA-depleted held-out metatranscriptomes (original held-out 0.971 → 0.994), no new errors | E018 |
| Anchor gate | Skip the start-anchor tag when the median read is under 60 bp or over 1 kb (ONT adapters, SOLiD/cfDNA): +22 correct runs, none broken (E016; the held-out part was informed by E015) | E016 |
| Read depth | 10k, 30k or 100k reads instead of 3k: 1/628 verdicts changes (a metatranscriptome on the LSU threshold); CPU per run grows 27× | E012 |
| Sampling bias | Middle or tail of the run instead of the head: 0/180 verdicts change (90 runs, 29 studies, 6 platforms) | E006 |
| ENA vs NCBI | Rust CLI on all 628 runs via ENA range reads: 628/628 verdicts match the NCBI-based fixture | E007 |
| Controls | synDNA pools 0.91–0.97; spiked saliva 0.11–0.42; no held-out run of another study ≥ 1% synDNA. PhiX in amplicon runs (low-diversity spike-in) and blanks | E008 |
| Host fraction | Not shipped. ≤ 5 MB sketch: held-out MAE 0.05–0.06 vs minimap2. CHM13 rDNA cross-hits microbial rRNA; host-depleted deposits keep human satellites | E009 |
| vs PARTIE | On the 231 runs in PARTIE's published calls (2020 snapshot): PARTIE 0.84 accuracy (held-out 63/67), seqsniff 1.00 (held-out 67/67). PARTIE puts metatranscriptomes and spiked or high-host shotgun runs in OTHER/AMPLICON, and blanks anywhere. The archive label is also perfect on this subset, so it shows read-based accuracy, not label errors | E010 |
| Reproduction | The packaged reader reproduces the 2026-12-10 prototype exactly on 55/55 runs that still served FASTQ | E001 |
| Rust vs Python | Identical features on all 968 runs, `anchor_kmer` included since E016's deterministic tie-break; identical verdicts (`cargo test`) | `just parity` |

## How results are reported (decided 2026-12-21, #60)

- **Uncertainty without priors.** We don't publish class probabilities. With no
  defensible prior, and about 54 independent studies, a "0.81" would claim precision we
  can't check. Each verdict instead gets:
  - `p_stable`: the chance it holds with more reads, from Beta posteriors on read
    counts. Exact and assumption-light.
  - a confidence tier: `clear`, `near-threshold`, `conflicting` or `unlike-training`.
- **The main result is accuracy against coverage.** That's the error rate of each tier
  on held-out studies, e.g. "`clear` covers y% of runs and is wrong x% of the time", and
  it's what a curator acts on.
- **The study is the unit.** Splits are by study; counts are given in studies as well as
  runs; confidence intervals come from a study-level bootstrap. Per-class recall and
  precision go next to overall accuracy, which shotgun dominates.
- **Clean held-out estimates.** Any held-out batch whose errors informed a design change
  (E015 → E016's short-read gate) is reported as such. Final numbers come from a fresh
  held-out batch picked the same way (E013 `pick_studies.py`).

## Speed

- **Remote (ENA).** 81 runs in 3 min 12 s at the default 4 concurrent requests, about
  25 runs a minute. All 628 benchmark runs took about 30 minutes. Per request, ENA took
  1–13 s (median 8.5 s in E001). On 2026-12-18 it at first refused many connections
  and answered 403; later in the day all 628 runs fetched cleanly.
- **Remote (NCBI, served from AWS).** `fastq-dump -X` reads only the spots it needs
  from the SRA Open Data bucket, at about 4.3 s per run. It scales linearly to 64
  concurrent fetches per host (716 runs a minute, no failures). At 128, 5% of fetches
  time out and throughput drops (E011).
- **Local.** About 0.2 s of CPU per run (628 cached runs in 14 s on 16 threads).
- **Binary.** Static (musl), with all references embedded: 12 MB before E018; the
  small-RNA sketch adds 2.2 MB.

## Findings worth a paragraph

- **Spacers.** N spacers before the primer (PRJNA911205's 515F with `NNNNN`) make
  amplicons look like shotgun on read-start diversity (`uniq20_frac` ≈ 0.51). Searching
  for primers over a 70-base window, and the SSU sketch, fix this. Prefix diversity
  alone fails.
- **Trimmed primers.** Many deposits (EMP V4) have primers removed, so reads start
  after the primer. Primer hits are then 0, but read-start position on E. coli
  coordinates (534 → V4) and the SSU sketch still identify them.
- **Short inserts.** Nextera XT on low input (skin, synDNA) gives 30–77% adapter
  read-through. Without trimming, the adapter becomes a shared "anchor" and the runs
  look like amplicons.
- **Strand.** In stranded RNA libraries, rRNA reads lie on one strand (0–6% plus);
  DNA is balanced (≈ 50%). This is free once rRNA reads are placed.
- **Metadata noise.** Some ERR runs report read counts that make paired data look
  single-end (bases per spot ≈ read length), so layout checks need file counts and
  read names, not just base counts.

## Figures to make

1. Feature space: `amplicon_read_frac` vs `rrna_lsu_frac`, colored by truth, held-out
   marked (`benchmark/features.tsv`).
2. E003: estimated vs true amplicon fraction, by donor protocol.
3. E002: SSU and LSU fraction distributions by class.
4. Confusion matrices, train and held-out (E005 `scores.md`).
5. E006: head vs middle/tail feature deltas.
6. 16S region calls on E. coli coordinates (E004).

## Limits to state

- **`metatranscriptome` means RNA went in, not RNA only.** Libraries of RNA and DNA together get the same call, and about
  1 in 5 RNA calls on WGS-labeled runs had no RNA (9 of 44; E033).
- **Fungal ITS2 amplicons with trimmed primers** can be called RNA: the LSU sketch contains ITS2
  k-mers, and only ITS primers override it (#86). The benchmark has no fungal ITS2 study.
- Labels are model-proposed and agent-reviewed; a human spot-check is pending.
- Low-biomass, host-depleted deposits (e.g. plasma cfDNA with host reads removed before
  upload) keep mostly contaminant microbial reads; their verdicts describe the remainder,
  not the library that was built (E024).
- Studies without open-access Methods are under-represented.
- Unstranded, rRNA-depleted metatranscriptomes with little bacterial RNA (host-rich
  samples) still look like DNA; the small-RNA signal needs bacterial transcripts.
- RNA libraries that are mostly SSU rRNA can be called amplicon, because any SSU read counts as amplicon-derived wherever it
  starts (two single-cell RNA-Seq studies in E035).
- Unknown amplicon markers (no listed primer, no rRNA hit) get no target.
- The synDNA reference is derived from pure-pool reads, not from the published
  sequences.
- PARTIE is compared from its published 2020 calls, not rerun (its databases' host was down). BMD-SRA has no released model or data (its Zenodo record is a poster), so it can't be compared.

## Funding

Supported by the National Cancer Institute of the National Institutes of Health under
award number R01CA230551 (curatedMetagenomicData, Levi Waldron and Sean Davis).

## Reproduce

```sh
cd calibration
just check                                     # lint, types, tests, rule quotes
uv run seqsniff-cal-benchmark build            # rules.tsv -> labels.tsv (ENA API)
SEQSNIFF_CACHE=... uv run seqsniff-cal-benchmark probe   # features (NCBI fastq-dump)
uv run python experiments/e005_decision/run.py # scores
cd .. && just check && SEQSNIFF_CACHE=... just parity && just bench-remote
```
