# E039: how often do seqsniff and the archive label agree with the protocol? A random sample of 3,000 runs

**Design, third version (2026-12-29), committed before any run was drawn.** The first (`1177cbf`) was committed before E038 started, the second
after a review by a model from another vendor. *What changed* is at the end.

**What had been seen when this version was written.** All of E038's 0.3.2 verdicts, their disagreements with the archive's labels, and what E040's
read-start check changes in them. E041's labels for 300 environmental studies are used to choose the method. So this isn't a check
of a method designed without sight of the surveys. What it does promise: nobody has seen a drawn run, and the method is frozen before the draw.

**What is tested.** The method frozen in step 4 of #96 (the repaired rule, an explainable boosting machine or a random forest), called *the frozen method* below. Its name, version and
commit are added here before the draw. **0.3.2 is scored on the same 3,000 runs** for comparison. Every candidate keeps 0.3.2's low-info checks, so both
are scored on the same population.

**Population.** Public SRA runs described as metagenomic by their source or organism (omicidx release of 2026-12-22): 12,388,129
runs. Before drawing, a dated list of accessions is frozen and a table gives the count at every step: no reads at NCBI, low-info, in
the benchmark, left to sample. The main estimate is **accuracy given a verdict other than low-info, from NCBI reads, in this population**.
It says nothing about metagenomes whose metadata doesn't say so. Coverage is reported next to it.

**Sample.** 3,000 runs. Cells are group (human; other vertebrate; not vertebrate; no host given) x 0.3.2's verdict (amplicon, shotgun, RNA, mixed) x what the
label claims (shotgun, amplicon, RNA, nothing). Each cell gets up to 20 runs; the rest go to cells in proportion to their size, so that the overall
estimate stays precise. Each cell is split by whether the frozen method changes 0.3.2's verdict. Both parts share the cell's 20: 10 each,
or all of a part that has fewer, with the rest going to the other part. Each part is weighted by its own size. Within a part: the lowest `md5("e039" + run)`. Cell sizes and weights are published.

**Two separate references. Neither is assigned from agreement with seqsniff.**

1. **Protocol evidence, tried for all 3,000 runs.** The study's open papers, and the submitter's own protocol, design and sample text. Two models from
   different vendors read it, blind to the archive's strategy, selection and source, titles written from them, either method's verdict and the
   alignment. A third agent settles disagreements, equally blind. Rubric, for the run itself:
   `shotgun DNA`; `amplicon` (template DNA, cDNA or not stated); `RNA`; `RNA and DNA together`; `amplicon and shotgun together`; `unclear`. Each needs a
   quote that a script finds word for word, marked *states the protocol* or *supports an inference*. `unclear` needs no quote.

   **Any reader can opt out.** The prompt says that `unclear` is a correct and expected answer, that there is no target for how many runs get
   settled, and that a guess does more harm than an `unclear`. The reader picks a reason: no protocol found; several kinds of library and nothing ties
   this run to one; the sources conflict; the text is too vague; or other, in a sentence.

   **The third agent can opt out too, and has to when the evidence is thin.** It isn't told to pick a winner. If either reader said `unclear`, it may give a
   type only with a quote that *states the protocol* for this run. Otherwise the run stays `unclear`.
2. **Alignment, for all 3,000 runs**, with E037's scripts and cutoffs unchanged. It covers runs with no protocol evidence. It isn't independent
   of the reads, and it met its own bar only for shotgun.

**Estimates.**

- **Main: accuracy against protocol evidence**, weighted by cell, and within a cell adjusted for how many runs had evidence.
- **Do runs without evidence differ?** Compare how often alignment agrees with the frozen method for runs with and without protocol evidence, in the same cells. If the
  weighted difference is over 3 points, the main estimate is reported as applying only to runs with evidence.
- **One weighted table of true type x verdict x label claim** gives everything else: the share of each verdict that the protocol supports, the share of each true type
  found (over all runs of that type, whatever their verdict), how often a discordant label is also inconsistent with the protocol, and how often any label is,
  concordant ones included.
- **RNA two ways:** RNA only, and RNA with or without DNA. A `WGS` label on an RNA virus genome follows the archive's
  conventions, so *breaks the convention* and *would mislead someone selecting DNA shotgun data* are counted separately.
- **Bounds.** Each measure is also given at its lowest and highest over the true types an unsettled run could have. Results among settled runs only are
  labeled descriptive.
- **Unclear runs are a result:** their weighted share is reported for each group and verdict, with the reasons.
- **Also:** using only quotes that state the protocol.
- **The frozen method against 0.3.2:** the difference in accuracy on the same runs, with its interval, and who is right where they differ.
- **Without E041's studies.** Their runs stay in the population. The weight they carry is reported, and the main estimate is also given without them,
  because the method was developed on them.
- **Uncertainty is tested too.** For each run the frozen method gives a probability per type and the set of types it can't rule out.
  - *Sets:* how often the set holds the true type, against the rate it claims. **It fails if the whole 95% interval over studies is below the claimed rate.**
  - *Probabilities:* mean stated probability of the verdict against observed accuracy, in ten bins of equal weight, and the calibration error over them.
    **A bin is overconfident if its stated probability is above the whole 95% interval.**
  - Both overall and by group. Failures are reported as failures; nothing is recalibrated on these runs.
- **Intervals.** 95%, for this archive as it is: resampling runs within cells. A second set, for studies in general, resamples whole studies
  across all their cells. No interval under 10 studies.

**Environmental runs** (not vertebrate) are reported on their own, by soil, water, plant and other. Nothing is borrowed from the vertebrate results. If protocol evidence
covers under a third of their weight, they get bounds only, and those bounds carry into the overall figure.

**Rules fixed now.** The frozen method is what gets reported, whatever the result, even if 0.3.2 does better. The cutoffs above don't move after the draw. The check is by aligners, models and
agents, with no human review, and the paper says so.

**What it can't settle.** Whether 16S came from DNA or cDNA, unless the protocol says. Studies with papers may be better documented than the rest; the
comparison above tests for that but can't rule it out.

This covers #91's question too: RNA-Seq-labeled runs called amplicon are cells of their own.

## What changed from the second version

Sean approved the changes proposed on #96 on 2026-12-29, before any run was drawn. How the cells are split and what counts as failing on uncertainty
were worked out by the agent when writing this version.

- It tests the method frozen in #96, not 0.3.2, which becomes the comparison. E038 showed 0.3.2 calling many amplicon runs RNA or mixed.
- The second version said it was written without looking at E038's verdicts. That no longer holds, and the design now says what had been seen.
- Cells are also split by whether the frozen method changes the verdict. The split shares the 20-run minimum, so small cells take no more of the 3,000 than before.
- Stated uncertainty is tested, with what counts as failing fixed here.
- The estimate is also given without E041's studies.

## What changed from the first version

- Agreement between seqsniff and alignment counted as truth, with an audit of 300. Both read the same library, the audit could only reach studies with papers, and
  even 100 of 100 right would leave an upper error limit near 3.6%. Protocol evidence is now sought for every run.
- The 97% and 30% switches are gone.
- The rubric now separates RNA-plus-DNA from amplicon-plus-shotgun.
- The cell minimum fell from 40 to 20 and the rest follow cell size: at 40, up to 2,560 of the 3,000 could have gone to small cells.
- Bounds are worked out for each measure, not only for accuracy.
- Not adopted: human review of ambiguous cases. Nobody is available to do it, so ambiguous runs stay `unclear` and widen the bounds.

**Added later the same day, also before any run was drawn** (Sean's request): readers can opt out, and the third agent can't turn an `unclear` into an answer
without a stated protocol. In E033 it sometimes did, by inference.

**Terms** (wording only; no measure changed). A label is *concordant* or *discordant* with the reads, as judged by seqsniff. It is *inconsistent with the
protocol* only where the protocol evidence shows it.
