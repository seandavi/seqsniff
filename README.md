# seqsniff

**What is this sequencing library, really?**

Public archives (SRA, ENA, DDBJ) label every run with a library strategy, selection and
source. Submitters write those labels, and they are often wrong: 16S amplicon data gets
labeled `WGS`, shotgun metagenomes get labeled `AMPLICON`, a shotgun run can carry ITS
amplicon reads, and an "extraction blank" can be nothing but adapter dimers. If you
reuse public data at scale, you find these the hard way, after the compute is spent.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/abstract-dark.svg">
  <img alt="seqsniff at a glance: input accessions or files; sample the first 3,000 reads with one ENA range request; per-read signals (primers, 16S start, SILVA rRNA sketch, start k-mer, LSU rRNA, strand, spike-ins); report a verdict with its reason and label checks. Benchmark: 166 of 171 held-out runs correct, 21 of 21 archive mislabels flagged." src="docs/figures/abstract-light.svg" width="100%">
</picture>

*Figure 1. seqsniff at a glance. It reads the first 3,000 reads of a run (one HTTP range
request to ENA, `fastq-dump` from NCBI, or a local file), tags each read with
amplicon, rRNA and control signals, and reports a verdict, the reason for it, and
whether the archive's labels agree. Bottom row: results on the Methods-labeled
benchmark ([benchmark/RESULTS.md](benchmark/RESULTS.md); PARTIE comparison in
calibration E010).*

`seqsniff` reads the first 3,000 reads of each run, from your local files or straight
from ENA with one HTTP range request (no full download), and reports what the reads say
the library is. It also says whether the archive's label agrees:

```
$ seqsniff SRR13536361 SRR22682774
run_accession  library_strategy  verdict   target           amplicon_frac  reason
SRR13536361    AMPLICON          amplicon  16S V3-V4|V3-V5  0.892          89% of reads look amplicon-derived
SRR22682774    WGS               shotgun                    0.004          random read starts; 0.4% amplicon-like reads
```

(Selected columns. The real output has the archive labels, a `label_flag` and every
feature.)

## Install

```sh
cargo install --git https://github.com/seandavi/seqsniff
```

This needs a Rust toolchain (1.82 or later; install one with [rustup](https://rustup.rs)).
Tagged [releases](https://github.com/seandavi/seqsniff/releases) will also carry
prebuilt binaries (static Linux x86_64/aarch64, macOS arm64/x86_64) and an installer
script, built by `dist` (`.github/workflows/release.yml`). You never need to wait for a
release: `cargo install --git` always builds the latest code.
The result is a single binary with its reference data built in, so it runs on HPC login
nodes as is. Reading local `.sra` files, or `--source sra`, also needs `fastq-dump` and `vdb-dump` from
[sra-tools](https://github.com/ncbi/sra-tools) on `PATH`.

## Use

```sh
seqsniff SRR13536361                          # a run, from ENA
seqsniff PRJNA385350 --rollup study.tsv       # every run in a study, plus counts per study
seqsniff PRJNA911205 --keep keep.tsv          # ...and a keep-list of the shotgun runs
seqsniff sample_R1.fastq.gz other.fq.gz       # local files (gzipped or not)
seqsniff run.sra                              # local .sra (needs fastq-dump)
seqsniff --source sra SRR13536361             # read from NCBI instead of ENA
seqsniff --format json PRJNA385350 > runs.jsonl
seqsniff --meta runs.tsv --source sra -j 64   # bulk: metadata from a TSV, reads from NCBI
seqsniff crosscheck runs.tsv --studies studies.tsv  # check runs against their siblings
```

`seqsniff crosscheck` is a second step over per-run output; it reads no sequence data.
It groups runs by study, instrument, layout and library source. A run that disagrees
with a confident group (at least 5 voting runs, 80% agreement) gets a `group_flag` with
the reason. The flag means "differs from its siblings", not "wrong": when a whole group
is miscalled, the flag lands on the runs that are right. `--groups` writes one row per
group. `--studies` writes one row per study: verdict counts, label and group flags, and
the design ("mixed design: amplicon + shotgun" when confident groups disagree). On the
benchmark, 11 of 13 flagged runs were errors (E022). Most errors are study-wide,
though, and the study summary is where those show up.

Remote mode is limited by the network: ENA takes 1–13 s per range request and refuses
connections from clients that go too fast; at the default `-j 4`, a study of 81 runs took
3 min 12 s (about 25 runs a minute). NCBI (`--source sra`, served from AWS) holds up to
about `-j 64` per host, 500–700 runs a minute (E011). For bulk runs, `--meta FILE` reads
the metadata (columns named as in ENA's filereport) from a TSV instead of asking ENA once
per run. `-j` bounds concurrent requests,
and refused or cut-off requests are retried with backoff. Local files are limited by
CPU: about 0.2 s of CPU per run, in parallel across cores.

`--config thresholds.toml` overrides the built-in thresholds ([thresholds.toml](thresholds.toml)).

### Examples

A WGS-labeled study that is really 16S (PRJNA1320699), two vaginal NovaSeq "WGS" runs
carrying ITS amplicon reads (PRJNA208535), and an elution blank (PRJNA1074773):

```
$ seqsniff SRR35267297 SRR32535886 SRR32535881 SRR28197418
run_accession  library_strategy  verdict   target        amplicon_frac  reason                                                      label_flag
SRR35267297    WGS               amplicon  16S V4|V4-V5  0.966          97% of reads look amplicon-derived                          label=WGS verdict=amplicon
SRR32535886    WGS               mixed     ITS1          0.249          random read starts, but 25% of reads look amplicon-derived  label=WGS verdict=mixed
SRR32535881    WGS               amplicon  ITS1          0.59           59% of reads look amplicon-derived                          label=WGS verdict=amplicon
SRR28197418    WGS               low-info                0.141          96% of reads are adapter dimers or have no insert
```

(Selected columns. SRR32535881 is 59% ITS reads, which tips it over the 50% amplicon
threshold; the benchmark counts it as `mixed`, one of its two train-split errors.)

### From Python

```sh
pip install "git+https://github.com/seandavi/seqsniff#subdirectory=python"   # needs a Rust toolchain
```

```python
import seqsniff
seqsniff.probe(["SRR13536361"])[0]["verdict"]   # 'amplicon', as the CLI would say
seqsniff.classify(read_sequences)               # {'verdict': {...}, 'features': {...}}
```

The bindings call the same library as the CLI, and give the same features on all 628
benchmark runs.

## Verdicts

| Verdict | Meaning |
|---|---|
| `shotgun` | A random-fragment DNA library (Illumina, Ion Torrent, BGI/MGI, ONT) |
| `amplicon` | A PCR-amplified marker gene. `target` names it where it can: the 16S region from where reads start (e.g. `16S V4\|V4-V5`; read 1 shows one end, so this is the set of regions consistent with it), or ITS/18S from primers |
| `mixed` | Random read starts, but at least 10% of reads look amplicon-derived; `amplicon_frac` is that share |
| `metatranscriptome` | RNA went into the library, perhaps along with DNA: LSU (23S/28S) rRNA reads, rRNA reads on one strand, bacterial small RNAs, or random-hexamer priming. On a run labeled as DNA, check the paper (see [limits](#status-and-limits)) |
| `low-info` | Near-empty (fewer than 1,000 reads in the archive, or under 100 readable), or mostly adapter dimers |

The rules are explicit and apply in order: low-info, metatranscriptome by LSU,
amplicon, metatranscriptome by strand, mixed, metatranscriptome by small RNAs or by
priming, shotgun. Each verdict comes with the
`reason` that decided it.

## How good is it

The benchmark has 3,115 runs from 205 studies. Each label comes from the study's
Methods (with a verbatim quote) or from an inspection rule ([benchmark/](benchmark/)).
The labels were proposed by a model and reviewed by an agent; a human check is pending.
Three batches were labeled and scored after the rule they test was fixed:

| Batch | Runs (studies) | Accuracy | Version |
|---|---|---|---|
| 3: human microbiome studies, chosen to be hard (E025) | 501 (27) | 0.936 | 0.2.0 |
| 4: other vertebrates (E027) | 719 (59) | 0.962 | 0.2.0 |
| 5: RNA and its look-alikes (E031) | 565 (38) | 0.947 | 0.3.0 |

RNA is the weak point: 126 of 152 RNA runs found in batch 5, with no false RNA call among
the other 413. The first version, on the nine held-out studies of the original 628 runs:

| Class | Runs | Precision | Recall |
|---|---|---|---|
| shotgun | 51 | 0.91 | 1.00 |
| amplicon | 90 | 1.00 | 1.00 |
| metatranscriptome | 15 | 1.00 | 0.67 |
| low-info | 15 | 1.00 | 1.00 |

166 of 171 held-out runs are correct, and all 21 known archive mislabels are flagged.
The five errors are rRNA-depleted, unstranded metatranscriptomes, which the v1 signals
can't tell from DNA. [benchmark/RESULTS.md](benchmark/RESULTS.md) explains every
error. The 16S region call is consistent with the Methods for 242 of 252 16S amplicon
runs (calibration E004). In in-silico mixtures, `amplicon_frac` recovers the amplicon
share to within about 0.3% (E003).

## How it decides

Amplicon libraries begin at a primer, so their reads share their first bases and come
from one gene; shotgun reads start anywhere. `seqsniff` first trims adapters and drops
reads with less than 30 bp of insert. It then tags each remaining read as
**amplicon-derived** if any of these hold:

- a known primer (16S, ITS, 18S) starts in its first 70 bases;
- it starts within 5 bases of where most of the run's reads start on E. coli 16S
  coordinates;
- it is an SSU rRNA read, by an embedded k-mer sketch of SILVA;
- it carries the run's most common start 12-mer (unless that is a tandem repeat).

The share of tagged reads is `amplicon_frac`. Together with LSU rRNA reads and the
strand of the rRNA reads, it feeds a short ordered rule:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/decision-dark.svg">
  <img alt="The v1 decision rule as six ordered checks: low-info, metatranscriptome by LSU rRNA, amplicon at 50% amplicon_frac, metatranscriptome by rRNA strand, mixed at 10%, otherwise shotgun." src="docs/figures/decision-light.svg" width="85%">
</picture>

*Figure 2. The v1 decision rule. The checks run in order, the first match gives the
verdict, and the verdict's `reason` column names the check. Thresholds are in
[thresholds.toml](thresholds.toml) (override with `--config`).*

| # | Check | Threshold (`thresholds.toml`) | Verdict |
|---|---|---|---|
| 1 | Near-empty or adapter dimers | archive read count < 1,000, or < 100 reads sampled, or < 50% of reads with an insert ≥ 30 bp | `low-info` |
| 2 | LSU-only rRNA reads | ≥ 2% | `metatranscriptome`, or `amplicon` if ITS primers are in ≥ 20% of reads and check 3 holds (#86) |
| 3 | `amplicon_frac` | ≥ 0.5 | `amplicon` |
| 4 | rRNA reads on one strand (away from the common start) | `\|plus − 0.5\| × 2 ≥ 0.85`, ≥ 20 reads | `metatranscriptome` |
| 5 | `amplicon_frac` | ≥ 0.1 | `mixed` |
| 6 | Reads from always-expressed bacterial small RNAs (tmRNA, 6S, RNase P, SRP; `srna_frac`, E018) | ≥ 1% | `metatranscriptome` |
| 7 | Random-hexamer priming at read starts, no library leader (`start_gc_delta`, `hexamer_score`, E031) | ≥ 0.03 and ≥ 0.30 | `metatranscriptome` |
| 8 | Otherwise | | `shotgun` |

*Table 1. The decision rule, with its thresholds. Figure 2 predates checks 6 (E018) and 7 (E031).*

**Why this order.**
- LSU comes before the amplicon check: an RNA library can be half SSU rRNA and would
  otherwise pass for an amplicon, while amplicon libraries have essentially no LSU-only
  reads (calibration E002).
- The strand check comes after the amplicon check, because amplicon reads all start on
  one strand too.

**How the thresholds were set.** We grid-searched the three main thresholds on the
benchmark's train split (amplicon 0.4–0.8, mixed 0.04–0.15, LSU 0.01–0.05), took
round values from the best region, and scored the held-out studies once (E005).

**Why rules, not a trained model.** Six checks are easy to port and test, each verdict
explains itself, and every benchmark error can be traced to a cause
([benchmark/RESULTS.md](benchmark/RESULTS.md)). The output includes every feature, so a
trained model can be fitted later if the rules fall short.

**Flags beside the verdict.**
- `label_flag`: the archive's `library_strategy` disagrees with the verdict.
- `layout_flag`: PAIRED with only one mate deposited, SINGLE with two files, or read
  length that contradicts the platform.
- `control_flag`: mostly PhiX or synDNA, or the spike-in share.

The method and every threshold were worked out in Python against the benchmark
([calibration/experiments](calibration/experiments/), E001–E010; summary in
[docs/manuscript-notes.md](docs/manuscript-notes.md)). The Rust port reproduces the
calibration's features and verdicts on all 628 runs (`just parity`, and `cargo test`).
To regenerate the figures, run `python3 docs/figures/make_figures.py`.

## Output

One row per run (`--format tsv`, the default, or `--format json` for JSON lines).

| Column | Meaning |
|---|---|
| `run_accession` | Run accession, or the file path for local input |
| `study_accession`, `sample_accession` | From ENA |
| `library_strategy`, `library_selection`, `library_source` | The archive's labels |
| `instrument_platform`, `instrument_model`, `library_layout`, `scientific_name`, `read_count` | Also from ENA |
| `verdict` | See [Verdicts](#verdicts) |
| `target` | Amplicon target/region, for `amplicon` and `mixed` |
| `amplicon_frac` | Share of informative reads that look amplicon-derived |
| `p_stable` | Chance the verdict would hold with more reads, from Beta(k+1, n−k+1) posteriors on the read fractions the rule compared (#60, E019). Below 0.95 the run is re-sampled at `--adaptive-reads` (10,000) and decided again; `reads_sampled` says which depth was used. It assumes the run's first reads are representative, so it can't see runs that hold several libraries |
| `confidence` | `clear`, `near-threshold` (`p_stable` < 0.95 even after adaptive depth), `conflicting` (a slice from inside the run is decided differently) or `unlike-training` (platform or read length the benchmark's train split doesn't cover). On a clean held-out batch, `clear` covered 90% of runs and was wrong 10.8% of the time (study bootstrap 4–20%); the other tiers were wrong 29–46% of the time (E021). Treat every non-`clear` verdict as "check this" |
| `middle_verdict` | Verdict on 3,000 reads from a quarter of the way into the run; empty when not checked. Checked only with `--source sra` (ENA's gzip can't be read from the middle), for runs of at least 6,000 reads; turn off with `--no-middle` (one extra fetch per run) |
| `reason` | The rule that decided the verdict |
| `label_flag` | `label=X verdict=Y` when `library_strategy` claims something else (WGS, AMPLICON and RNA-Seq make claims; OTHER doesn't) |
| `layout_flag` | Layout and platform disagreements: PAIRED with one non-interleaved FASTQ and one read per spot (one mate deposited), SINGLE with two FASTQ files, long reads on a short-read platform or the reverse |
| `control_flag` | `mostly PhiX` / `mostly synDNA` when at least half the reads are control reads; otherwise the spike-in share when it is at least 1% |
| `error` | Why a run couldn't be read; the other columns are then empty |
| `reads_sampled`, `informative_reads`, `informative_frac` | Reads parsed, and those with an insert of at least 30 bp after adapter trimming |
| `read_len_median`, `read_len_cv`, `insert_len_median` | Read and insert lengths |
| `adapter_frac`, `dimer_frac` | Reads with adapter sequence; with almost no insert |
| `polyg_frac`, `n_base_frac`, `low_complexity_frac`, `qual_alphabet` | Quality signals |
| `top10_prefix_frac`, `uniq20_frac` | Read-start diversity (first 20 bases) |
| `primer_best`, `primer_best_frac`, `primer_best_offset`, `primer_any_frac`, `primer_16S_frac`, `primer_ITS_frac`, `primer_18S_frac` | Primers found in the first 70 bases |
| `anchor_kmer`, `anchor_frac`, `anchor_tandem` | The most common 12-mer at read starts, its share, and whether it is a tandem repeat |
| `anchor_downstream_frac` | Among reads carrying the anchor, the share of the most common 12-mer 20 bases past it (−1 with fewer than 10 such reads). Below 0.05 the anchor is a library leader (e.g. ONT adapters or barcodes) followed by random sequence, not a primer, and doesn't tag reads (E023) |
| `ecoli_mapped_frac`, `ecoli_start`, `ecoli_start_frac`, `region_16s` | Where reads start on E. coli 16S, and the regions that implies |
| `primer_target`, `target_call` | Target from primer names; the combined target call |
| `rrna_ssu_frac`, `rrna_lsu_frac` | SSU and LSU-only rRNA read fractions |
| `srna_frac` | Share of reads from always-expressed bacterial small RNAs (tmRNA, 6S, RNase P, SRP; Rfam), rRNA reads never counted: about 0 in DNA, up to a quarter of reads in RNA libraries (E018) |
| `rrna_mapped_reads`, `rrna_plus_frac` | 16S reads away from the common start, and the share on the plus strand |
| `amplicon_read_frac` | As `amplicon_frac` |
| `dup_read_frac`, `kmer_shared_frac` | Exact duplicate reads; share of 21-mers seen in more than one distinct read |
| `gc_mean`, `gc_sd`, `start_entropy` | Composition, and per-cycle base entropy over the first 30 cycles |
| `interleaved_frac` | Share of adjacent read pairs that share a spot name (about 1 for an interleaved paired FASTQ) |
| `phix_frac`, `syndna_frac` | Reads that are PhiX174, or synDNA spike-ins (exact 21-mers) |
| `start_gc_delta`, `hexamer_score` | Random-hexamer priming, the mark of cDNA (E031): extra GC in read cycles 1-6 over the read body, less any in cycles 7-12; and the weight of the hexamer signature in the start profile, about 1 in a random-primed library and 0 otherwise. Each alone is fooled by some DNA kits, so the rule needs both |

`--slices FILE` writes one row per sample of reads taken from each run (`head`, `head_deep`
when a run near a threshold is read deeper, `middle`), with its own verdict, every
feature, and base counts by read cycle (`start_counts`: `A,C,G,T` for cycles 1-30, then 31-300
pooled), so verdicts and tiers can be recalculated without the reads.
`--rollup FILE` writes counts by verdict per study. `--keep FILE` writes the shotgun
runs as `ncbi_accession` and `biosample` columns, sorted by BioSample, for pipelines
such as nextflow_telemetry's `nf-client add-samples`.

## Status and limits

- **Platforms.** Calibrated on Illumina, Ion Torrent, 454, PacBio, ONT and BGISEQ runs,
  mostly human microbiome studies.
- **Missed RNA.** Unstranded, rRNA-depleted RNA libraries can read as shotgun, most of all
  when they are mostly host (#18). 0.3.0's priming check recovers some.
- **RNA calls on runs labeled WGS.** We checked 44 such runs against their papers (E033):
  22 were RNA with no sign of DNA, 13 RNA and DNA together, 8 DNA and one an amplicon. The reads
  can't show whether DNA went in as well.
- **Unknown markers.** Amplicons of markers with no listed primer and no rRNA hit (e.g.
  nematode ITS2) are called `amplicon` with an empty target.
- **Sampling.** Only the start of each file is read. Reading the middle or the end of
  90 runs instead changed no verdict (E006).
- **Planned.** A host-DNA fraction (#19), mock-community detection (#20), prebuilt
  binaries (#15) and Bioconda (#16).

## Related tools

On the 231 benchmark runs that PARTIE's published calls cover, PARTIE is right on 193 (0.84) and seqsniff on all 231. PARTIE misses metatranscriptomes and spiked or high-host shotgun runs (calibration E010). BMD-SRA has released no model to compare against.

- [PARTIE](https://github.com/linsalrob/partie) (Torres et al., *Bioinformatics* 2017):
  a random-forest classifier of SRA runs as amplicon or shotgun, from downloaded reads
  and local databases.
- [BMD-SRA](https://doi.org/10.5281/zenodo.11615627) (2024): a boosting model that
  separates metagenomes, amplicons, single-cell and isolate genomes.

## License and data

[MIT](LICENSE). The embedded rRNA sketches are derived from SILVA 138.2 (CC BY 4.0); see
[reference/README.md](reference/README.md). Contributions are welcome; see
[CONTRIBUTING.md](CONTRIBUTING.md) and the [Code of Conduct](CODE_OF_CONDUCT.md).
