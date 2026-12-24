# E030: can a new signal find more RNA? Two models, asked separately (#18)

**Question.** The rule misses about a quarter of metatranscriptomes. What in the reads marks
RNA that it doesn't measure?

**Method.** `gpt-6.3-astra` and `claude-fable-5-2` got the same brief (`BRIEF.md`), the 1,330
runs labeled before batch 3 with their reads, and a scorer that holds out each study
(`evaluate.py`). They were told not to look for batch 3 and 4 results, and their
transcripts show no sign that they did. `gemini-4-carbon` stopped on a billing cap with no result.
Their proposals were then frozen, with cutoffs fitted on all development runs, and run once on
batches 3 and 4 (`frozen.py`).

**Both found random-hexamer priming.** cDNA made with random hexamers has a fixed base bias in
its first dozen cycles. They measure it differently: astra as extra GC in cycles 1-6, fable as
a fit to a signature learned from outside public runs. Each added two more signals (their reports).

**Result.**

| | Development, each study held out: RNA / false RNA | Batches 3+4: RNA (of 156) / false RNA | Batches 3+4 accuracy |
|---|---|---|---|
| shipped rule | 119 of 149 / 27 | 116 / 7 | 0.952 |
| astra | 146 / 3 | 138 / 17 | 0.961 |
| fable | 132 / 5 | 143 / 23 | 0.961 |
| **both must agree** to call a shotgun run RNA | 132 / 27 | **137 / 7** | **0.969** |

- **Neither is ready alone.** The accuracy gain on batches 3+4 is +0.010 (95% CI -0.010 to
  +0.031) for astra and +0.009 (-0.025 to +0.042) for fable.
- **The false alarms are whole shotgun studies, and different ones:**
  - fable: PRJNA1096733 (12 runs), a QIAseq FX kit, whose enzymatic fragmentation resembles
    priming bias; PRJNA1013552 (6), where the host small-RNA signal fires on DNA;
  - astra: PRJEB82667 (6), Oxford Nanopore; PRJNA1264467 (4), where the host rRNA signal fires
    on a clinical DNA library.
- **Agreement** adds 21 RNA runs in batches 3+4 and no false RNA call. On fable's 137 fresh
  public runs (archive labels) it adds 4 of 60 and none.
- **The proposals to veto LSU calls** cut false RNA calls on development runs (27 to 3 and 5) but
  hardly fired on batches 3+4, so they are unproven.

**Caveats.** The agreement rule was thought of after seeing batches 3 and 4, so its row is
exploratory. Those batches are now spent for RNA work: a number for the paper needs a new held-out
batch, with RNA studies and shotgun made with enzymatic kits and on Nanopore. Random-primed DNA (SISPA,
some whole-genome amplification) should look like RNA to both; neither set tests it.

**Next, if adopted.** Reduce the two priming scores to one signal, port it, then score a new batch.
The surveys can't be rescored for it from saved features: it needs base counts by read cycle, which
`--slices` holds from 0.2.2 on (`from_counts.py` rebuilds both priming scores from them, within
0.0005 on all 2,550 benchmark runs).

The scripts have the original paths under `/data/davsean/seqsniff-rna-panel/`.
