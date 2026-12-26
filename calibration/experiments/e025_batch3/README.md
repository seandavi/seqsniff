# E025: Clean held-out evaluation on batch 3 (501 runs, 27 studies) (#71)

**Question.** What is the true held-out accuracy of the current rule (with E023's ONT leader
anchor fix and E021's confidence tiers) on studies no design decision or tuning has ever seen?

**The clean held-out set: E013 batch 3.**

- **How it was picked.** 43 studies, by `pick_studies.py --batch 3`: same strata and CRC32
  order, excluding batches 1 and 2. All held out before labeling.
- **Dossiers and proposals.** Dossiers generated with `seqsniff-cal-evidence` using the
  cdsci-lake PMC OA export (`pmc-e013b3`). Rules proposed by `claude-opus-5-5` from Methods
  text blind to seqsniff's verdicts.
- **Review.** Same mechanical rules as batches 1 and 2 (`benchmark/README.md`):
  - *Rejected (7 rules / 5 studies):* random-amplification viromes (PRJNA494633,
    PRJNA804384 NetoVIR, PRJNA1210680); host tumor tissue FFPE RNA/DNA (PRJNA922183;
    kept for #47); hybrid-capture targeted metagenomics (PRJNA1241481).
  - *Narrowed / adjusted (2 rules):* PRJEB30796 MiSeq phage rule narrowed to avoid
    phi-29 MDA-amplified runs; PRJNA1247491 shallow shotgun narrowed to `sample_alias~^AGM`.
  - *Accepted:* 43 rules from 27 studies, 501 runs (128 amplicon, 7 low-info, 60
    metatranscriptome, 306 shotgun).
- **What makes it clean.** It was picked, labeled, and scored after every design change
  (E016–E024). Nothing was tuned on it.

**Tiers.** Evaluated exactly as defined in E021:
1. `unlike-training`: platform not in train split or read length outside 50–10,045 bp.
2. `conflicting`: slice from inside the run (3,000 reads from 1/4 into run) differs from head.
3. `near-threshold`: `p_stable` < 0.95.
4. `clear`: everything else.

**Result: batch 3 (501 runs, 27 studies).**

| Tier | Runs | Coverage | Error rate |
|---|---|---|---|
| `clear` | 439 | 87.6% | **4.8%** |
| `near-threshold` | 5 | 1.0% | 40.0% |
| `conflicting` | 23 | 4.6% | 39.1% |
| `unlike-training` | 34 | 6.8% | 0.0% |

Study-level bootstrap (2,000 resamples of studies; `batch3_bootstrap.tsv`):

- **Overall accuracy:** **0.936** (95% CI 0.885–0.976).
- **`clear` tier error rate:** **0.048** (95% CI 0.012–0.101), at **0.876** coverage (0.791–0.946).

**Recall by assay:**

| Assay | Runs | Correct | Accuracy |
|---|---|---|---|
| amplicon | 128 | 128 | 1.000 |
| low-info | 7 | 7 | 1.000 |
| shotgun | 306 | 292 | 0.954 |
| metatranscriptome | 60 | 42 | 0.700 |

**Comparison across all benchmark sets under the current rule:**

| Set | Split | Runs | Studies | Overall acc | `clear` coverage | `clear` error rate |
|---|---|---|---|---|---|---|
| **batch 3** | heldout | 501 | 27 | **0.936** | 87.6% | **4.8%** |
| batch 2 | heldout | 362 | 27 | 0.887 | 87.3% | 8.2% |
| e013 | heldout | 96 | 8 | 0.938 | 71.9% | 5.8% |
| e013 | train | 244 | 16 | 0.844 | 87.3% | 6.6% |
| v1 | heldout | 171 | 9 | 0.994 | 97.7% | 0.0% |
| v1 | train | 457 | 21 | 0.996 | 99.6% | 0.4% |

*(Note: on batch 2, the post-E023 rule improved the clear tier error rate from 10.8% to 8.2%.)*

**What it shows.**

- **The headline accuracy is 0.936 (CI 0.89–0.98), with 4.8% error in `clear`.**
- **The tiers concentrate errors but don't contain them.** `conflicting` and
  `near-threshold` are wrong about 40% of the time, but they hold only 11 of the 32
  errors. The other 21 are in `clear`, 13 of them metatranscriptomes from two studies.
- **Most label flags here are false.** 42 runs are flagged and 12 are truly mislabeled (all
  PRJEB14084). By kind, WGS called amplicon is right in 12 of 14 flags; every other kind
  is wrong. Flags need a Methods check before they count as mislabels (E026).
- **Amplicon and low-info detection are essentially solved** (100% on batch 3 across 135 runs,
  covering MiSeq, NovaSeq, HiSeq, 454, and PacBio Sequel full-length 16S).
- **`unlike-training` performed cleanly:** SOLiD 5500xl 35 bp reads (PRJEB34992) and PacBio
  Sequel full-length 16S amplicons (PRJNA1192962) were flagged as outside training, and all
  34 runs were decided correctly.
- **Where errors remain:** host-dominated metatranscriptomics (#18, #47). The 18 metatranscriptome
  errors on batch 3 are mucosal biopsies (PRJNA1100419: 7 runs called shotgun) and oral biofilm
  cDNA (PRJNA1192962: 7 runs called shotgun, 1 conflicting) where host mRNA and non-coding RNA
  dwarf bacterial rRNA/mRNA.
