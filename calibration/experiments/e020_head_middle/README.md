# E020: Head vs middle: does a second slice of the run catch unrepresentative heads? (#60)

**Question.** E019 found runs whose first reads aren't representative (PRJNA400628:
several libraries in one run), which `p_stable` can't see. Does deciding a slice from
inside the run as well, and flagging disagreement, catch them? Is disagreement a useful
`conflicting` signal?

**Method.**

- **The slice.** `run.py` fetches 3,000 reads from inside every benchmark run with
  `fastq-dump -N` (NCBI; a mid-run slice costs about the same as the head, E006). It
  starts a quarter of the way in by the archive read count.
  - *Why a quarter:* for some ERR runs ENA's `read_count` counts both mates, so half of it
    landed on the last spot in a first attempt, which returned one read.
- **Deciding it.** Features come from the shipped code; head and middle are decided
  separately. Runs with an archive count under 6,000 are skipped (81 of 968).

**Result** (887 runs compared):

| Head and middle | Runs | Studies | Head verdict wrong |
|---|---|---|---|
| agree | 861 | 53 | 24 (2.8%) |
| **disagree** | **26** | 7 | **24 (92%)** |

- **Disagreement is a precise flag.** It marks half of all errors (24 of 48) with 2 false
  alarms:
  - PRJNA922078: head metatranscriptome (right), middle shotgun;
  - PRJNA1177009: head shotgun (right), middle metatranscriptome.
- **What it catches:**
  - PRJNA528960 (9) and PRJNA400628 (10): the two flagged-label studies;
  - PRJNA1195215 (3): LSU near the threshold;
  - PRJEB49206 (1) mixed;
  - PRJNA540900's total-RNA run (1).
- **The flagged labels are probably right.** In PRJNA528960 and PRJNA400628 the middle
  of each run agrees with the Methods (shotgun). The rRNA-rich reads sit at the start of
  the run. `benchmark/README.md` is updated.
- **It doesn't catch** the errors whose head and middle agree (24): unstranded host RNA
  (#18, #47), ONT/SOLiD remnants, and label conflicts that hold throughout the run.

**Limits.**

- **One extra fetch per run.** NCBI throughput roughly halves.
- **NCBI and local files only.** ENA serves gzip, which can't be read from the middle
  without decompressing everything before it. A local file needs reading halfway too.

**Decision.** Use head–middle disagreement as the `conflicting` tier's main signal.

- On by default with `--source sra`.
- For ENA, the tier isn't available. The output will say "head only", not claim
  consistency.

Implemented with the tiers (step 3 of #60).
