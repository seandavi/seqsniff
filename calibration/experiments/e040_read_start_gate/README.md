# E040: use read-start diversity before calling RNA or mixed (#96)

**Question.** Does asking "do the reads all start in the same few places?" stop amplicons from being called RNA or
`mixed`, without losing real RNA or mixtures?

**Design, fixed before scoring.**

- **Test for repetitive starts**, three versions: U: `uniq20_frac` < u. UK: U and `kmer_shared_frac` >= k.
  E: lowest base entropy at any single read cycle 1-15 < e.
- **Where it applies,** two versions. *Gate:* a run with repetitive starts that reaches the LSU or `mixed` verdict is called
  `amplicon` instead. *First:* a run with repetitive starts is `amplicon` right after the low-info checks.
- **Cutoffs** come from the train split only: the middle of the widest range that changes no correct train verdict.
- **Pick** the version with the fewest correct verdicts lost over all batches; ties go to *gate* (it changes less), then to fewer features.
- **#92, separately:** `uniq20_frac` >= 0.6 and `primer_any_frac` < 0.1 blocks the amplicon step.
- **Not a clean test.** Every batch has been used before, and the problem was found in the surveys. The benchmark can show harm here, but hardly
  benefit. Benefit needs the new environmental labels (#96, step 2).
