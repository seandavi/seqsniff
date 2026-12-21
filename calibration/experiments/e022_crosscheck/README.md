# E022: Cross-sample checks (`seqsniff crosscheck`) on the benchmark (#60)

**Question.** Runs of one study, instrument, layout and library source almost always
share a library prep. Does flagging runs that disagree with a confident group catch
errors the per-run tiers call `clear`?

**Method.**

- **Input.** `run.py` builds a per-run table for all 1,330 benchmark runs: E021's verdict
  and confidence tier, plus the archive's study, instrument, layout and library source.
  It runs the real `seqsniff crosscheck` on it.
- **The group rule,** fixed before running:
  - a group is confident with at least 5 voting runs and at least 80% agreement;
  - low-info and errored runs neither vote nor get flagged;
  - a voting run whose verdict differs from a confident group's majority gets a
    `group_flag`.
- **Group sizes.** Benchmark groups are small (rules sample at most 12 runs), so this is a
  lower bound on what full studies give.

**Result.** 93 of 115 groups are confident.

| Set | Runs | Errors | Flagged | Flagged and wrong | `clear` errors | `clear` errors flagged |
|---|---|---|---|---|---|---|
| all | 1,330 | 98 | 13 | 11 (85%) | 56 | 5 |
| batch 2 (clean) | 362 | 50 | 4 | 2 | 35 | 1 |

- **Flags are precise but rare.** 11 of 13 flagged runs are wrong: isolated odd runs in
  a study, e.g. a mixed call among shotgun siblings (PRJEB49206, PRJEB60557), a total-RNA
  run called amplicon (PRJNA540900), and one missed metatranscriptome (PRJNA716119).
- **Most errors can't be caught this way.** They're study-wide: the whole group shares
  the wrong verdict (plasma cfDNA, ONT urine, host-rich RNA), so there's no odd one out.
  Only 5 of 56 `clear` errors are flagged.
- **When the majority is wrong, the flag lands on the right runs.** In PRJNA854064 most
  ONT runs are wrongly called amplicon, and `crosscheck` flags the 2 correct shotgun runs.
  A flag means "differs from its siblings", not "wrong". For the study-wide case the
  signal is the study summary: one design for the whole study plus label flags on most of
  its runs. That's where a curator should look.

**Decision.**

- Ship `seqsniff crosscheck`:
  - `-o` per-run table with `group_flag`;
  - `--groups` one row per group;
  - `--studies` one row per study: verdict counts, label and group flags, and the design
    (one assay, or "mixed design" when confident groups disagree).
- It's a curation aid that reads per-run output only. It doesn't change verdicts, and it
  isn't counted in the per-run tiers.
- `--rollup` stays, superseded by `--studies`.
