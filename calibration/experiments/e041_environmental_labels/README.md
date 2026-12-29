# E041: protocol labels for environmental runs (#96, step 2)

**Why.** The benchmark is nearly all human and vertebrate, and 88% of its amplicons are 16S. It can't show whether E040's check is right, or
calibrate a probability for soil, water or plant samples.

**Design, fixed 2026-12-28 before any study was picked or labeled.**

- **Frame** (`frame.py`): E038's runs (not vertebrate, or no host given) with a verdict other than low-info, whose BioProject is named in a PMC Open Access
  paper and isn't in the benchmark or its candidates. 22,981 studies.
- **Sample** (`pick.py`): 300 studies, one run each, so the study is the unit. 15 strata by archive label x 0.3.2 verdict x whether E040 changes
  it. Disputed strata are oversampled on purpose. Studies in salted md5 order; within a study, the run with the lowest salted md5. Stratum sizes are kept for
  weighting. A study is used once, in the first stratum that takes it, smallest strata first.
- **Two halves.** In each stratum, picks alternate between *development* and *locked*. **Locked runs are labeled with the rest, but their labels
  aren't joined to verdicts or features until step 4's candidates are frozen.** The assignment is in `key.tsv`, outside git, with its sha256 below.
- **Labels, blind** (`label.py`, E033's method): two models from different vendors read the study's papers and the run's sample metadata. They aren't shown the
  archive's strategy, selection or source, the verdict, or how the run was sampled. `unclear` is an acceptable answer. Every other label needs a quote that a script
  finds word for word in the material.
- **Settling.** Agreement on the label with both quotes found stands. A third agent settles the rest from the same material, and may give a label only
  with a quote that states the protocol; otherwise `unclear`.
- **No human review.** Labels are by models; anything that uses them says so.

**Labels:** `rna`, `dna`, `amplicon` (with its marker), `both` (RNA and DNA in one library), `amplicon_and_shotgun`, `capture`, `unclear`.

**What the development half is for:** checking E040, and tuning step 3's candidates and their calibration. **What would sink E040:** in the changed strata, more
than 10% of the labeled development runs aren't amplicons.

`key.tsv` sha256: `028065cd8491d9f3b6c8995b8a7a6b0d0483ad11a263cf65a799f3805acdbf62`
