# Experiments

A lab notebook for the calibration work. Each experiment is a directory `eNNN_<slug>/` with:

- `run.py`, which regenerates its outputs. Run it from `calibration/` with
  `uv run python experiments/eNNN_<slug>/run.py`. Remote experiments resume where they
  stopped.
- the outputs: TSVs of accessions, labels and features, never reads;
- `README.md`: question, method, result, and what we decided. It's written for reuse in
  the manuscript.

| ID | Question | Result |
|---|---|---|
| [E001](e001_seed_reproduction/) | Does the packaged reader reproduce the prototype's features? | Yes. All 55 runs that were re-probed and still served FASTQ match exactly. ENA flakiness: 10/66 runs failed after retries. |
| [E002](e002_rrna_sketch/) | Can a few-MB embedded k-mer sketch measure the rRNA read fraction? | Yes. SILVA SSU (3.9 MB) and LSU-minus-SSU (1.4 MB) sketches at scale 1/16. 16S amplicons ≥0.82 SSU vs shotgun ≤0.027; metatranscriptomes stand out on LSU (median 0.26). |
| [E003](e003_mixtures/) | Does `amplicon_read_frac` recover the amplicon share of a mixture? | Yes: in 800 in-silico mixtures (5 amplicon protocols, 0–70%), the estimate is the true fraction + ~0.3%. |
| [E004](e004_targets/) | Is the target/region call consistent with the Methods? | 16S gene right in every 16S call; region consistent in 242/252 16S runs. ITS1 9/19 (3 called ITS2, 7 primer-trimmed). Unknown markers get no call. |
| [E005](e005_decision/) | Do explicit thresholds separate the classes? | 455/457 train, 166/171 held-out correct; all known archive mislabels flagged. The 5 held-out errors are unstranded, rRNA-depleted metatranscriptomes. |
| [E006](e006_sampling_bias/) | Is the head of a run representative? | Yes, for verdicts: 0 of 180 middle/tail slices (90 runs, 29 studies, 6 platforms) changed verdict; feature shifts are small (95th pct. amplicon fraction ±0.015). |
| [E007](e007_ena_source/) | Does the Rust CLI, reading ENA, match the NCBI-based fixture? Do layout checks work? | Yes: 628/628 verdicts agree, no fetch errors. `layout_flag` catches the 12 PRJNA758208 runs labeled PAIRED with only mate 2 deposited, and nothing else. |
| [E008](e008_controls/) | Can seqsniff report PhiX and synDNA spike-in shares? | Yes: pure synDNA pools score 0.91–0.97 and spiked saliva/mock runs 0.04–0.42, with no held-out run of another study at ≥ 1%. PhiX shows up in amplicon runs and blanks. A mock-community sketch isn't done yet. |
| [E009](e009_host/) | Can a small embedded sketch estimate the human DNA fraction? | Not well enough to ship yet: at ≤ 5 MB, held-out MAE 0.05–0.06 vs minimap2. CHM13's rDNA matches microbial rRNA (fixed by subtracting SILVA), and host-depleted deposits keep human satellites that the sketch counts but `minimap2 -x sr` doesn't map. |
| [E010](e010_partie/) | How does seqsniff compare with PARTIE? | On the 231 benchmark runs in PARTIE's published calls (2020): PARTIE 193 correct (0.84; held-out 63/67), seqsniff 231 (held-out 67/67). PARTIE misses metatranscriptomes and spiked or high-host shotgun runs, and has no low-info class. The archive label is also perfect on this pre-2020 subset. |
| [E011](e011_sra_concurrency/) | How far do remote `fastq-dump` reads (NCBI, served from AWS) scale with concurrency? | Linearly up to 64 concurrent fetches (716 runs/min, no failures, ~4.3 s per run). At 128, 5% time out (all fine on retry) and throughput drops to 293 runs/min. |
| [E012](e012_read_depth/) | Do more reads (10k, 30k, 100k) change the verdict, and what do they cost? | Barely: 1 of 628 verdicts changes (a metatranscriptome on the LSU threshold), while CPU grows from 0.36 to 9.8 s per run. Keep 3,000 reads. |
| [E013](e013_corpus/) | Across the Microbiome Repo catalog (981,889 runs), how often do labels disagree with the reads, where do seqsniff and PARTIE disagree, and what should we label next? | 929,667 runs probed (51,654 not public: dbGaP). 0.1.0 flags 6.6% of runs against their label, but E015 shows those flags include known false positives. 43 studies picked for labeling; 24 added to the benchmark. |
| [E015](e015_expanded_benchmark/) | How does the v1 rule score on the 24 studies added from the corpus? | 0.79 train / 0.83 held-out on them (vs 0.996 / 0.971 on the original). Errors: ONT adapters and very short reads read as amplicon anchors, rRNA-rich runs labeled DNA (flagged), unstranded rRNA-depleted RNA (#18), host-rich clinical libraries (#47). |
| [E016](e016_anchor_gating/) | Should the start-anchor tag skip long reads (ONT adapters) and very short reads (35–50 bp)? | Yes: a 60–1,000 bp median read-length gate fixes 22 runs and breaks none (new studies 0.84 train / 0.94 held-out; original unchanged). The held-out gain is partly informed by E015. Anchor ties are now deterministic; Rust and Python match on every feature. |
| [E017](e017_threshold_search/) | Should the main thresholds move on the expanded benchmark? | No (judgment). The best train setting (mixed 0.15, LSU 0.04) gains 7 train runs and loses 5 held-out ones, all in the 2–4% LSU band where DNA and RNA overlap. Needs a second RNA signal (#18). |
| [E018](e018_small_rna/) | Can always-expressed bacterial small RNAs (tmRNA, 6S, RNase P, SRP) detect unstranded, rRNA-depleted RNA? | Yes, where there's bacterial RNA: shotgun ≤ 0.23%, amplicons 0, RNA studies up to 23%. A 1% rule fixes 4 of the 5 PRJNA716119 runs v1 always missed (original held-out 0.971 → 0.994), no new errors. Host-rich RNA stays unsolved. Shipped as `srna_frac`. |
| [E019](e019_p_stable/) | Does `p_stable` (Beta posteriors on the deciding read fractions) say when more reads would change a verdict, and does adaptive depth pay off? | Partly. 2.3% of runs are below 0.95; re-sampling those at 10k gains 1 run for 5% more time (10k for all is worse and 3× slower). `p_stable` is conservative for sampling noise but misses runs whose head isn't representative (PRJNA400628: several libraries in one run). Next: a head-vs-middle check. |
| [E020](e020_head_middle/) | Does deciding a slice from inside the run as well catch unrepresentative heads? | Yes: head and middle disagree on 26 of 887 runs, and 24 of those are errors (92%), half of all errors. The two flagged-label studies are runs whose start isn't representative. NCBI/local only; one extra fetch per run. |
