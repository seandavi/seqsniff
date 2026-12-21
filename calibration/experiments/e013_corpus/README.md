# E013: seqsniff over the Microbiome Repo catalog

**Questions.**

1. Across a whole public corpus, how often do archive labels disagree with the reads?
2. Where do seqsniff and PARTIE disagree?
3. Which runs should we label next, so the benchmark covers what the 628-run set
   doesn't? Above all that means more metatranscriptome studies for #18. There, all 5
   held-out errors come from one study (PRJNA716119), and only 3 metatranscriptome
   studies are in the benchmark.

**Status.** The probe ran 2026-12-19 08:35 to 2026-12-20 22:25 on onclappc02 (about
38 h; dbGaP studies slowed it, see below), followed by the ENA retry, the summaries, the
candidate set and the read cache. Results are below (issue #45). Corpus outputs
aren't in git (about 1M rows). Per AGENTS.md, the full table goes to Hugging Face
(#22). Only the small summaries below and `candidates.tsv` are committed.

## Results (seqsniff 0.1.0, 3,000 reads)

**These are 0.1.0's verdicts, not validated rates.** E015 scores 0.1.0 at about 80% on
the 24 studies newly labeled from this corpus, against 97–99% on the original
benchmark. Its errors cluster on ONT, very short reads, host-rich clinical libraries
and some rRNA-rich DNA runs. So the flag counts below include known false positives. They
show where to look, not how often archives are wrong. Re-tuning comes first (E015).

- **Coverage.**
  - 929,667 of 981,889 runs probed.
  - 51,654 have no public FASTQ at NCBI or ENA: 57 dbGaP-controlled studies, 43,327 runs
    of them TEDDY (PRJNA416160).
  - 568 other errors: 534 ENA 404s in 3 studies, plus 34 connection errors.
- **Verdicts.** Shotgun 809,953 (87.1%), metatranscriptome 43,024 (4.6%), amplicon 29,704
  (3.2%), low-info 29,444 (3.2%), mixed 17,542 (1.9%).
- **Label flags.** 61,773 runs (6.6%) in 1,282 studies. In 457 of those studies, half or
  more of the runs are flagged. By kind:

  | Archive label | Verdict | Runs | Studies |
  |---|---|---|---|
  | WGS | amplicon | 21,626 | 336 |
  | WGS | metatranscriptome | 18,653 | 528 |
  | WGS | mixed | 12,152 | 578 |
  | RNA-Seq | shotgun | 5,054 | 183 |

  `flagged_studies.tsv` lists them by study. The top of the list includes studies whose
  Methods confirm the flag, e.g. PRJEB77729: archive WGS, but MiSeq 16S V4 per the
  Methods (E015).
- **Metatranscriptome calls on DNA-labeled runs.** These are usually not near the
  threshold (median LSU 13%). Two explanations show up:
  - the catalog's own `nucleic_acid` is wrong for some RNA studies (it marks PRJNA398089,
    a benchmark metatranscriptome, as DNA);
  - host RNA, or host-rich clinical samples (5,856 of these runs are blood or tissue).

  These are #47's territory.
- **PARTIE.** 204,539 runs overlap. On the 170,872 that both call AMPLICON or WGS, the
  two agree on 86.2% (`partie_three_way.tsv`). The biggest disagreement: PARTIE says
  AMPLICON and seqsniff says shotgun (13,876 runs) or metatranscriptome (5,486).
- **Platforms.** ABI SOLiD runs here are 35–36 bp, ONT runs are long, and the
  benchmark had no study of either. Their verdicts were untested until E015.

## Studies picked for labeling (`pick_studies.py` → `picked_studies.tsv`)

**What was picked.** 43 studies: per stratum, the eligible studies in CRC32 order, plus
one study each for ABI SOLiD, ONT and DNBSEQ. A study is eligible with at least 10
candidate runs in the stratum and at least one PMC Open Access paper that names it
(`pmc_counts.tsv`, from cdsci-lake). A third are held out, by CRC32, before any label
existed.

**Why hash order.** Taking the biggest studies, or those seqsniff looked right on, would
bias the benchmark toward what the tool already does well.

**What came of them.**

- **Proposals.** Dossiers and proposals followed the existing pipeline. The PMC export
  needed one fix: a literal list of paper ids, because a subquery scanned the whole
  passages table, over 30 min. `lake_pmc_evidence.py` now uses the list.
- **Unresolved.** 17 of the 43 studies got no rules; mostly thin dossiers with no Methods
  text.
- **Review.** Of 36 proposed rules, the agent review rejected 6 and narrowed 1 (see
  `benchmark/README.md`, "E013 additions").
- **Added.** 30 rules from 24 studies: 340 runs, 96 held out.

## Corpus

- **Source.** Microbiome Repo (Olm lab), fetched 2026-12-19 from
  microbiome-repo.colorado.edu: `data/package/catalog_runs.parquet` (997,068 runs) and
  `data/catalog_studies.parquet`. *Why this catalog:* it's the corpus
  curatedMetagenomicData curation seeds new studies from, and that curation is where the
  mislabels that motivated seqsniff turned up. It is human and curated, and it already carries archive metadata
  for every run.
- **Dropped.** 1,934 runs in retired studies (no longer in the catalog) and 13,245 in the
  one controlled-access study (no public reads). That leaves 981,889 runs.
- **Duplicates.** `catalog_studies` has two rows for 115 studies, an active row and a
  retired one. Joining on it naively double-counts runs, so we keep only active rows.
- **Gut first, then the rest.** 609,491 gut runs, then the other body sites. *Why:* gut
  is what #22 promised and what the benchmark is mostly built from. Running it first
  means a partial run is still useful.
- **Scope.** The catalog has no `AMPLICON`-labeled runs; it was built to be shotgun. So
  this corpus can show mislabels in one direction only: labeled WGS (or RNA-Seq) but
  something else.

## How it's run (`scripts/corpus_run.py`), and why

- **Reads from NCBI (`--source sra`), not ENA.** NCBI serves read slices from the SRA
  Open Data bucket on AWS. That sustains about 700 runs a minute at 64 concurrent
  fetches (E011); ENA manages about 25 a minute at its polite 4. ENA would take
  about 27 days, NCBI about a day.
- **64 concurrent fetches (2 workers × `-j 32`).** That's E011's measured limit, used
  with backoff: the CLI retries each run 4 times, and the driver discards and retries,
  after a 10-minute pause, any chunk where most runs failed (treated as an outage).
  *Why 2 workers:* each chunk's last few slow runs overlap the other worker's work, so
  64 slots stay busy.
- **3,000 reads per run.** E012: 10k–100k reads change 1 verdict in 628, at 2.7–27×
  the CPU. 3,000 is also where the thresholds were calibrated.
- **Metadata from the catalog (`--meta`, #41), not ENA.** One ENA lookup per run, done
  serially, is about 1M requests and days of time. The catalog already has the
  fields the label check needs.
- **Chunks of 2,000 runs, written atomically.** Each chunk is written to `.tmp` and then
  renamed, so killing the job loses at most the chunks in progress. Rerunning skips
  finished chunks.
- **A pinned binary.** `bin/seqsniff` (main @ 1d77033, version 0.1.0) is copied out of
  the repo, so a rebuild during the run can't change results halfway.
- **Errored runs are retried from ENA (`retry`).** Every NCBI error is "item not found",
  and there are two kinds:
  - **Not mirrored yet:** recent ENA submissions (PRJEB10xxxx) that NCBI hasn't copied.
    ENA serves them.
  - **Not public anywhere:** dbGaP-controlled studies. The catalog marks their reads
    `open` and only their metadata `controlled`. TEDDY (PRJNA416160) alone is 43,327
    runs; NCBI answers "Access denied", and ENA lists no FASTQ.

  *Why ask ENA in bulk first:* letting the CLI look each errored run up would mean
  about 50k serial requests, about 14 h, mostly on runs that ENA doesn't serve either.
  `retry` asks ENA's portal search about 1,000 runs per request (about 1 s each),
  fetches only runs that have FASTQ (`--meta` with `fastq_ftp`, `-j 4`), and records the
  rest in `retry/unavailable.tsv`. `collect` then marks them "not available: no public
  FASTQ at NCBI or ENA", so the summaries report them apart from real errors. Found
  2026-12-20, about 868k runs in (#50).
- **Cost of those runs in the probe itself.** The CLI retries every `fastq-dump` failure
  4 times with backoff, so a chunk of 2,000 inaccessible runs takes about 47 min to
  produce nothing (TEDDY: about 22 chunks). Not fixed in the pinned binary mid-run; the
  CLI fix (don't retry permanent errors) is #51.
- **The sra-tools cache is off, and its root is off `/home`.** `/home` is 95% full, and
  caching would store blobs we don't need.

**Known gaps.**

- `layout_flag` can't fire on NCBI-read runs, because the catalog has no `fastq_ftp`
  file count. It can fire on the ENA-retried runs, which look up `fastq_ftp`.
- PARTIE's calls come from an SRA snapshot of 2020-09-25 and cover only runs public by
  then.
- None of the three sources (archive, PARTIE, seqsniff) is ground truth. Tables count
  disagreements and don't judge them.

## Summaries (`run.py`)

- `by_strategy.tsv`, `by_site.tsv`, `by_platform.tsv`, `by_catalog_nucleic_acid.tsv`:
  verdict counts.
- `label_flags.tsv`: runs and studies per label flag.
- `flagged_studies.tsv`: per study, sorted. Studies with most runs flagged are likely
  study-level mislabels, not single odd runs.
- `partie_three_way.tsv`: archive label × PARTIE × seqsniff, on PARTIE's two-way task
  (amplicon vs WGS, where WGS includes metatranscriptomes).
- `errors.tsv`: errors left after the retry.
- `summary.md`: the headline numbers.

## Candidate set (`select.py` → `candidates.tsv`), and why

**Strata.** Each stratum is a question the benchmark can't answer yet:

| Stratum | Why | Cap per study |
|---|---|---|
| `rna_label` | Runs the catalog calls RNA (its `nucleic_acid`, or a transcriptomic `library_source`): many more metatranscriptome studies for #18 | 30 |
| `rna_label_called_dna` | Labeled RNA but called DNA: either seqsniff's #18 blind spot (unstranded, rRNA-depleted) or a mislabel | 30 |
| `dna_label_called_rna` | Labeled DNA but called metatranscriptome: a mislabel or a false RNA call | 30 |
| `lsu_borderline` | LSU fraction 1–4%, around the 2% threshold. E012 shows calls here flip with sampling noise | 20 |
| `label_flag` | seqsniff contradicts the archive: the headline claim, which needs checking against Methods | 30 |
| `mixed`, `low_info` | Rare classes, with few studies in the benchmark | 20, 10 |
| `partie_amplicon_seqsniff_wgs`, `partie_wgs_seqsniff_amplicon`, `partie_other` | The two read-based tools disagree; one of them is wrong | 20, 20, 10 |
| `genomic_source` | `library_source=GENOMIC` (37,394 catalog runs, 250 studies): candidate isolates and host WGS for #47's `not_metagenomic` class, found inside a metagenome catalog | 20 |
| `background_shotgun` | Ordinary agreeing runs (3 each from 1,500 random studies), to estimate the false-flag rate where nothing looks odd | 3 |

**How runs are chosen.**

- **Caps per study** keep a few large studies from dominating any stratum, which would
  repeat the single-study problem behind #18.
- **Picks are deterministic.** Runs are ordered by CRC32 of the accession, so reruns
  pick the same runs.
- **A run can be in several strata**, listed `;`-separated.

**What the set is for.**

- Label a held-out-by-study sample of it with the existing evidence pipeline (dossier,
  proposed rules, verbatim-quote check, human spot-check).
- Run the #18 signal experiments on the cached reads.

## Read cache (`prefetch.py`), and why our own

- **Where reads go.** The first 10,000 reads of each candidate go to `$SEQSNIFF_CACHE`
  (`/data/davsean/seqsniff-cache` on onclappc02) as `{run}.sra1.10000.fq.gz` (NCBI, the
  benchmark's naming) or `{run}.ena.10000.fq.gz` (ENA).
- **Why 10k, not the 3k default.** #47 asks how its signals separate at 3k vs 5k vs 10k
  reads. A run's first 3k and 5k reads are prefixes of its first 10k, so one fetch
  serves all three. The cost is about 2× the fetch time and 3× the disk, still small
  for a few tens of thousands of runs.
- **Why not the sra-tools cache.** Ours is about 0.2–0.6 MB per 3k reads, in a format both the
  Python calibration and the Rust CLI (local FASTQ input) read. The sra-tools cache stores
  raw blobs, larger and opaque.
- **Why only the candidates.** Fetching again costs little (about 700 runs a minute), so
  caching the whole corpus (about 580 GB) wouldn't buy much. The running job wasn't
  restarted to save reads.
- **Rate.** 32 fetches at a time from NCBI, half of E011's limit, because by then this is
  the only job. ENA-only runs go 4 at a time.

## Reproduce

```sh
# from calibration/, with fastq-dump on PATH
uv run python scripts/corpus_run.py prepare RUNS.parquet STUDIES.parquet ROOT/olm-2026-12-19
uv run python scripts/corpus_run.py run ROOT/olm-2026-12-19 ROOT/bin/seqsniff 3000
SEQSNIFF_CACHE=... experiments/e013_corpus/pipeline.sh ROOT   # retry, collect, summarize, select, cache
```
