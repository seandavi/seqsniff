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
