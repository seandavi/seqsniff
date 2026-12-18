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
