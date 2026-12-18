# seqsniff

**What is this sequencing library, really?**

Public archives (SRA, ENA, DDBJ) label every run with a library strategy, selection and
source, but submitters write those labels and they are often wrong. 16S amplicon data
gets labeled `WGS`; shotgun metagenomes get labeled `AMPLICON`; a shotgun run can carry
ITS amplicon reads; an "extraction blank" can be nothing but adapter dimers. If you reuse
public data at scale, you find these the hard way, after the compute is spent.

`seqsniff` reads a few thousand reads from each run, either from your local files or
straight from ENA with an HTTP range request (no full download), and reports what the
reads say the library is:

```
$ seqsniff SRR13536361 SRR18964826 PRJNA385350
run           label     verdict    target   detail
SRR13536361   AMPLICON  amplicon   16S V3   341F at read start in 35% of reads
SRR18964826   WGS       shotgun    -        random read starts, no primers
...
```

> **Status: early development.** Nothing above works yet. The method is being calibrated
> in Python against a labeled benchmark; the tool itself will be a single Rust binary.
> See the [milestones](https://github.com/seandavi/seqsniff/milestones).

## Planned features

- **Assay verdict:** shotgun, amplicon, mixed (shotgun with amplicon reads mixed in),
  or low-information (blanks, adapter dimers, near-empty runs).
- **Amplicon target:** 16S region (V4, V3–V4, V1–V3, …), ITS1/ITS2, or 18S, from primer
  signatures.
- **Label check:** compares the verdict with the archive's metadata and flags
  disagreements.
- **Per-study rollup:** which runs to keep, as a TSV you can feed to a pipeline.
- **Inputs:** run or study accessions (remote, from ENA), local `.fastq.gz`, or local
  `.sra` (via `fastq-dump`, if installed).
- **Later:** metatranscriptome vs metagenome, rough host-DNA fraction, known spike-ins
  and controls (PhiX, synDNA, mock communities), layout checks.

## How it decides

Amplicon libraries begin at a primer, so their reads share the same opening bases;
shotgun reads start anywhere. `seqsniff` combines that read-start diversity with primer
matches and the fraction of reads that look like rRNA marker genes. Thresholds come from
a benchmark of runs whose true assay is known from the papers' Methods sections, and the
benchmark results will be published here.

## Related tools

- [PARTIE](https://github.com/linsalrob/partie) (Torres et al., *Bioinformatics* 2017):
  random-forest classifier of SRA runs as amplicon or shotgun, from downloaded reads and
  local databases.
- [BMD-SRA](https://doi.org/10.5281/zenodo.11615627) (2024): boosting model that
  separates metagenomes, amplicons, single-cell and isolate genomes.

## License

[MIT](LICENSE). Contributions are welcome; see [CONTRIBUTING.md](CONTRIBUTING.md) and the
[Code of Conduct](CODE_OF_CONDUCT.md).
