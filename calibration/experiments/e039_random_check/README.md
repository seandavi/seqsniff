# E039: how often is seqsniff right across the archive? A random sample of 3,000 runs

**Design, committed 2026-12-26 before any E038 result existed and before any run was drawn.** The vertebrate and catalog scans (E026, E034) were already
done and their totals had been seen.

**Frame.** All 12,388,129 runs of E026, E034 and E038 that got a verdict other than `low-info`, from NCBI. Runs without a
verdict and low-info runs are counted and reported, not sampled. Runs in the benchmark are left out.

**Sample.** Cells are group (human; other vertebrate; not vertebrate; no host given) x verdict (4) x what the label claims (shotgun; amplicon; RNA; nothing).
Each non-empty cell gets up to 40 runs; the rest of the 3,000 are spread over cells in proportion to the square root of
their size. Within a cell: the lowest `md5("e039" + run)`. Every run then has a known chance of selection, and results are weighted by its inverse.

**Truth, in this order.**

1. **Alignment**, with E037's scripts and cutoffs unchanged, on up to 100,000 reads seqsniff didn't use.
2. **Alignment and seqsniff agree:** accepted as right, subject to the audit below.
3. **They disagree, or alignment can't say:** two models from different vendors read the study's paper and the run's metadata, blind to the
   archive's label, the verdict and the alignment call, with E033's question and rules (a quote that a script finds word for word).
   A third agent settles disagreements, equally blind.
4. **Audit.** 300 of the agreeing runs (100 each called amplicon, shotgun and RNA, or all there are, by lowest `md5("audit" + run)` among those with an
   open paper) go through step 3 as well, mixed in with the others so that readers can't tell them apart.

**Measures.** 95% intervals by resampling studies within cells, 2,000 times; none for fewer than 10 studies.

- **Main:** the weighted share of verdicts that are right, overall and for each group.
- For each verdict, the share that are right; for each true type, the share found.
- Of runs whose label seqsniff contradicts, the share where the label really is wrong, by kind of label.
- The archive's own error rate: the weighted share of runs with a wrong label, by label and group.

**Runs nobody can settle** (alignment undecided or against, and no usable paper) are not dropped silently. Each measure is given
three ways: among settled runs, and with every unsettled run counted as wrong and as right.

**Rules fixed now.**

- If fewer than 97% of audited agreements are right for a verdict, agreement isn't accepted as truth for that verdict. Its rate is then estimated from
  the audited and paper-read runs alone.
- If more than 30% of a group's weight is unsettled, that group gets the range only, not a single number.
- Nothing in seqsniff changes because of this sample. 0.3.2 is what gets reported, whatever the result.
- The check is by aligners, models and agents. The paper says so.

**What it can't settle.** Whether 16S came from DNA or cDNA (counted as amplicon either way). Libraries of RNA and DNA together count as RNA, as the
documentation defines it. Papers are missing for some kinds of study more than others, which is why the ranges are given.

This covers #91's question too: RNA-Seq-labeled runs called amplicon are cells of their own.
