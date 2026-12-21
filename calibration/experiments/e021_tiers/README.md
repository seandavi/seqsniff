# E021: Confidence tiers, measured on a clean held-out batch (#60)

**Question.** #60 replaces probabilities with prior-free confidence tiers whose error
rates are measured. On studies no design decision has seen, how often is each tier wrong,
and how much of the data does each cover?

**The clean held-out set: E013 batch 2.**

- **How it was picked.** 43 studies, by `pick_studies.py --batch 2`: same strata, same
  CRC32 order, excluding batch 1. All held out.
- **What came of it.** Labeled with the same pipeline and reviewed (`benchmark/README.md`).
  31 studies got rules: 362 runs from 27 studies (74 metatranscriptome runs, 45 amplicon,
  237 shotgun, 6 low-info).
- **What makes it clean.** It was picked and labeled after E016–E020, and nothing is
  tuned on it. The earlier held-out sets aren't clean: their errors shaped E016 (the
  anchor gate) and E020 (head vs middle).

**Tiers.** Defined before this scoring; the first that applies wins.

1. **`unlike-training`:** the platform isn't in the train split, or the median read
   length is outside its range (50–10,045 bp).
2. **`conflicting`:** a slice from inside the run (E020: 3,000 reads from a quarter of the
   way in) is decided differently from the head.
3. **`near-threshold`:** `p_stable` < 0.95 (E019).
4. **`clear`:** everything else.

**Result: batch 2 (362 runs, 27 studies).**

| Tier | Runs | Coverage | Error rate |
|---|---|---|---|
| `clear` | 325 | 89.8% | **10.8%** |
| `near-threshold` | 8 | 2.2% | 37.5% |
| `conflicting` | 7 | 1.9% | 28.6% |
| `unlike-training` | 22 | 6.1% | 45.5% |

Study-level bootstrap (2,000 resamples of studies; `batch2_bootstrap.tsv`):

- **Overall accuracy:** 0.862 (95% CI 0.75–0.95).
- **`clear` error rate:** 0.108 (0.04–0.20), at 0.90 coverage (0.81–0.97).

**What it shows.**

- **The tiers concentrate errors.** Outside `clear`, 40% of runs are wrong, against
  10.8% inside.
  - `unlike-training` catches PRJNA1228250, whose deposited reads are 32–45 bp, shorter
    than anything in training: all 10 runs wrong. It also flags DNBSEQ (PRJNA1300960),
    a platform with no train study: all 12 right.
- **But `clear` isn't safe on new sample types.** Most clean-batch errors are
  confidently wrong: every one has `p_stable` ≈ 1, and head and middle agree.
  - plasma cfDNA called metatranscriptome or mixed: PRJEB21872 (9), PRJEB100700 (6);
  - ONT urine metagenomes called amplicon: PRJNA854064 (9);
  - host-rich RNA called shotgun: PRJNA727609 (8), CSF in PRJNA752873 (4).

  The tiers measure sampling and how well the head represents the run, not whether a
  sample type is new. cfDNA and clinical ONT were barely in training (one study each).
- **The head–middle check is weaker here than in E020.** There it marked 24 errors with
  2 false alarms, but those errors had shaped the check. On the clean batch it flags 7
  runs, 2 of them wrong.
- **The honest number.** The rule's clean held-out accuracy is 0.86. The earlier
  held-out numbers (0.94–0.99) are optimistic: they come from sets whose errors shaped
  the rule. The published estimate should come from batch 2, or a later batch,
  reported with its study-level interval.

**What would make `clear` safer** (not done here; any change informed by batch 2 needs a
batch 3 to measure):

- **Sample type in `unlike-training`.** Flag runs whose `scientific_name` or body site
  (plasma, CSF, urine) has few training studies.
- **#47's host fraction.** cfDNA and host-rich RNA are mostly human.

**Decision.** Ship tiers 2–4 as defined; the `conflicting` check runs with
`--source sra` or local files. For tier 1, ship the platform and read-length range.
Report per-tier error rates from batch 2, with this caveat.
