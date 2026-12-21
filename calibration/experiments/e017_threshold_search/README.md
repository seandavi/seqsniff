# E017: Re-search the main thresholds on the expanded benchmark

**Question.** With 968 runs (E013 additions) and the anchor gate (E016), do the
amplicon, mixed and LSU thresholds still hold, or should they move?

**Method.** `run.py` grid-searches `min_amplicon_frac` (amplicon 0.4–0.7, mixed
0.06–0.2) and `metatranscriptome.min_lsu_frac` (0.015–0.05) on the train split (701
runs). It reports held-out counts (267 runs) for each setting but doesn't choose with
them (`grid.tsv`).

**Result.**

| Setting (amp / mixed / LSU) | Train correct (701) | Held-out correct (267) |
|---|---|---|
| shipped 0.5 / 0.1 / 0.02 | 660 | 256 |
| best on train 0.5 / 0.15 / 0.04 | 667 | 251 |

**Where the two differ, run by run:**

- **Train, +7 for the alternative.**
  - Shotgun runs with LSU at 2.8–3.6%: PRJNA1195215 (2), PRJEB13870 (1). Mixed calls
    on PRJEB49206 (2).
  - Flagged-label runs: PRJNA528960 (3), PRJNA400628 (1).
  - Minus one real mixed run (PRJNA208535).
  - Without the two flagged studies, the alternative still wins by 4 (635 vs 631).
- **Held-out, −5 for the alternative.**
  - It loses 7 metatranscriptomes with LSU at 2–4%: PRJNA716119 (4) and PRJNA922078 (3,
    the unstranded case).
  - It gains 2 runs from PRJEB60557.

**What it means.**

- DNA and RNA runs overlap in the 2–4% LSU band, at 3,000 reads (E012: calls there flip
  with sampling).
- Raising the threshold trades RNA recall for a few near-threshold DNA runs. Train and
  held-out disagree about that trade, a sign the choice is fitting a handful of runs in
  the band.
- No LSU threshold fixes this. It needs a second RNA signal (#18) or more RNA studies.

**Decision (judgment, open for review).** Keep the shipped thresholds. Strictly by the
"choose on train" rule, the alternative would win. But its gain rests on 4–7 runs in a
band that E012 shows is noisy, and it gives up held-out metatranscriptome recall.
Revisit after #18.
