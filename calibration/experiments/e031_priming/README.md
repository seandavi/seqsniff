# E031: random-priming as a second RNA signal, scored on a new batch (#83)

**Design, fixed 2026-12-24 before batch 5 was picked.** One new step, last before `shotgun`: call
`metatranscriptome` when all three hold.

- `start_gc_delta` >= 0.03: GC in read cycles 1-6 above the read body, less any excess in cycles
  7-12 (E030's astra score, over distinct inserts).
- `hexamer_score` >= 0.30: weight of the random-hexamer signature in the start profile, fitted
  with the Tn5 and enzymatic signatures (E030's fable score).
- No library leader (`anchor_frac` >= 0.01 with `anchor_downstream_frac` < 0.05; E023).

Both come from base counts by cycle (`--slices`; `../e030_rna_panel/from_counts.py`). The cutoffs sit
inside a wide plateau (`tune.py`) on the 2,550 runs labeled so far, all of which are development data for
this: 26 of the 63 RNA runs the rule calls shotgun are rescued, in 6 of 12 studies, with no false
call among 1,267 other runs in 103 studies. E030's other signals (host rRNA, small RNAs, the
LSU vetoes) are left out: they added false calls or never fired on unseen data.

**What would count as holding up, also fixed in advance.** On batch 5: more RNA runs found than the
shipped rule, in at least two studies; and new false RNA calls in no more than 1% of ordinary shotgun
runs. Random-primed or amplified DNA is reported separately, whatever it shows.
