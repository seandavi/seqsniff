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

## Result (2026-12-24)

**Calls.** 3,954 of 3,973 runs could be read. 148 (3.7%) are called RNA: 3,710 are shotgun, 61 amplicon, 24 mixed and
11 low-info. Only 55 of the 148 have an open-access paper, so all 55 were taken, with 20 controls.

| What the library was made from | Called RNA (55) | Called shotgun (20) |
|---|---|---|
| RNA | 22 | 0 |
| RNA and DNA together | 13 | 0 |
| DNA | 8 | 15 |
| An amplicon | 1 | 0 |
| Unclear | 11 | 5 |

- **It fails the bar we set.** 22 of 44 known libraries are RNA only: 0.50 (95% CI 0.36-0.64), against the 0.80
  we asked for; 0.40 if every unclear one were wrong.
- **Most of the misses did contain RNA.** 13 of the 22 were made from RNA and DNA together, nearly all virus surveys that
  reverse-transcribed total nucleic acid. Counting those, 35 of 44 (0.80, CI 0.65-0.89) had RNA in them. **We
  chose that count after seeing the data**, and it is 0.795, still just under the bar.
- **The archive label is wrong more often than not here.** For 36 of the 44, `WGS` from a DNA source doesn't describe the
  library: 35 held RNA and one was an amplicon.
- **Little shotgun data is lost.** 8 of 44 were DNA. If that share held for all 148 calls, about 0.7% of runs labeled
  WGS from a DNA source would be wrongly called RNA.
- **No RNA among the shotgun calls:** 0 of 15 (upper limit 0.20), so this says little about missed RNA.

**Decision, by the plan: no rule change.** One cause covers more than half of the misses, but it isn't a fault the rule can
fix: reads from RNA look the same whether or not DNA was in the tube. So the third branch applies. The documentation
now says that `metatranscriptome` means RNA went into the library, perhaps along with DNA, and that a call on a
DNA-labeled run needs a look at the paper. The rule is frozen at 0.3.2.

**Read this before citing it.**

- **Labels are by models and an agent, not a person.** The two models agreed on 56 of 75 runs. The agent settled the
  other 19, 8 of them as RNA and DNA together, where one model had usually said `unclear`. On the RNA-called runs
  where the models agreed and gave a label: 18 RNA, 5 both, 7 DNA, 1 amplicon.
- **Papers were needed.** The 93 RNA-called runs with no open-access paper are unchecked.
- **The agent wasn't blind to everything.** It knew most of the sample had been called RNA, though not which runs.
- **LSU drives it.** 43 of the 44 known calls came from LSU reads, one from priming (wrong: a DNA library). One is
  too few to judge priming on DNA-labeled runs. The other 7 DNA libraries have LSU shares of 3% to 57%, which overlap
  the RNA ones, so a higher threshold wouldn't separate them.
- **Evidence top-up.** Before any labeling, 22 dossiers with under 12 Methods sentences were given more
  (`label.py`, `top_up`).
