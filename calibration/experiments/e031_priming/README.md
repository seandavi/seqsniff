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
this: 25 of the 63 RNA runs the rule calls shotgun are rescued (first written as 26, which left
out the leader check), with no false
call among 1,267 other runs in 103 studies. E030's other signals (host rRNA, small RNAs, the
LSU vetoes) are left out: they added false calls or never fired on unseen data.

**What would count as holding up, also fixed in advance.** On batch 5: more RNA runs found than the
shipped rule, in at least two studies; and new false RNA calls in no more than 1% of ordinary shotgun
runs. Random-primed or amplified DNA is reported separately, whatever it shows.

## Batch 5, and the result

**The batch.** 64 studies picked from archive metadata and the submitters' protocol text
(`strata.sql`, `pick_studies.py`), leaving out the public studies the signature was built or tried on.
38 could be labeled: 565 runs, 152 of them RNA in 13 studies. Picks, scoring script and labels
were each committed before scoring. Review decisions are in `benchmark/README.md`.

| | Runs (studies) | RNA found: shipped, with priming | False RNA: shipped, with priming | Accuracy |
|---|---|---|---|---|
| **all** | 565 (38) | 117, **126** of 152 | 0, **0** of 413 | 0.931, **0.947** |
| picked for RNA | 215 (14) | 108, 117 of 142 | 0, 0 of 73 | 0.828, 0.870 |
| enzymatic fragmentation | 96 (6) | | 0, 0 | 1.000, 1.000 |
| long-read studies | 88 (4) | | 0, 0 | 1.000, 1.000 |
| ordinary shotgun | 108 (9) | | 0, 0 | 1.000, 1.000 |
| amplified-DNA picks | 58 (5) | 9, 9 of 10 | 0, 0 of 48 | 0.966, 0.966 |

**It meets both criteria:** more RNA in three studies (two were needed), and no new false call. So it
ships in 0.3.0, as the last check before `shotgun`. `run.py` scored it once; the shipped code
gives the same verdict on all 565 runs.

**How much it is worth.** RNA recall goes from 77% to 83% here. The accuracy gain without the
amplified-DNA picks is +0.018, 95% CI 0.000 to +0.048 (resampling studies): real but modest. Six of the
nine runs are one study (PRJNA1005695, zebrafish tissue).

**What it doesn't settle.**

- **Random-primed DNA is untested.** No pick in that stratum turned out to be SISPA or similar with
  usable labels; phi29-amplified and hybrid-capture libraries were rejected, as in earlier batches.
  It would probably be called RNA.
- **Long reads are thin:** one Nanopore and two PacBio studies. The rest of that stratum was labeled on
  its Illumina runs, or had no FASTQ at ENA.
- **Still missed (26):** 12 are ICU surface swabs (PRJNA703385) labeled from a title, and 8 host-tissue
  libraries (PRJNA800593) with no priming signature.

**The surveys** run on 0.2.2. Their `slices.parquet` holds the counts, so 0.3.0's verdicts can be worked
out from it without the reads.
