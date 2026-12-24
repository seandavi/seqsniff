# E033: when a run labeled WGS is called RNA, is it RNA? (#88)

**Question.** In E013, 18,653 runs labeled WGS in 528 studies were called `metatranscriptome`. Either the
archive mislabels many RNA libraries, or seqsniff discards good shotgun data. How often is the call right?

**Design, fixed 2026-12-24 before any run was called or labeled.**

- **Frame.** Microbiome Repo catalog runs labeled `WGS` with source `METAGENOMIC` or `GENOMIC` (nothing in the
  label says RNA), with at least 1,000 reads, in studies not already in the benchmark or its candidates.
  One random run per study (lowest salted md5), so the study is the unit.
- **Calls.** seqsniff 0.3.2, NCBI, defaults: every run in the frame.
- **Sample.** Studies with a PMC Open Access paper naming the BioProject. In salted md5 order: 60 whose
  run is called RNA, and 20 controls whose run is called shotgun. If fewer than 60 are eligible, all of them.
- **Labels, blind.** The 80 are shuffled together. Two models from different vendors each read the study's dossier
  and the run's sample metadata, and say what went into the run's library: `rna`, `dna`, `amplicon`, `both`
  (RNA and DNA in one library), or `unclear`. They aren't told the archive's strategy, selection or source for
  the run, seqsniff's call, or that a sample was drawn on it. Each label but `unclear` needs a quote found
  verbatim in the dossier or metadata. Agreement stands; disagreements are settled by an agent from the same material
  before the calls are joined.
- **Measure.** Of the RNA-called runs with a label other than `unclear`: the share labeled `rna`, with a
  95% Wilson interval. `both` is reported separately, and counts as not RNA. Also given: the share if every
  `unclear` were wrong; and the split by the reason seqsniff gave. The controls estimate how often the
  labeling says `rna` for a run called shotgun.

**What we do with it, also fixed in advance.** One round only.

- **At least 80% right:** report it as a finding about archive labels. No change to the rule.
- **Under 80%, and one cause explains at least half of the errors:** fix that cause, check that the benchmark
  doesn't get worse, and test the fix on RNA-called studies not in this sample.
- **Under 80%, with no such cause:** no new signal. `metatranscriptome` calls on DNA-labeled runs are documented
  as RNA-like and uncertain, with this rate.

Then the rule is frozen for the paper.
