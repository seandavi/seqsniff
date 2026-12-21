# E023: Is a shared read start a primer or a library leader?

**Question.** The start-anchor tag counts reads that share the run's most common start
12-mer as amplicon-derived. That catches amplicons whose primers were trimmed and that
the SSU sketch misses (E016). It also fires on library leaders. In PRJNA854064 (ONT,
batch 2) every read starts with a PCR-barcoding primer tail
(`GGCGTCTGCTTGGGTGTTTAACC…`). E016's long-read gate (> 1 kb) misses it, because these
reads were trimmed to a median of 473 bp. How do we tell the two apart?

**First try: switch the tag off by platform (ONT, PacBio).** Rejected.

- It fixed 11 runs and broke 14: PRJNA1283282, an ONT amplicon study that depends on the
  anchor because the SSU sketch misses its reads (as E016 showed).
- Read-length variability doesn't separate the platforms either. Some ONT runs vary
  little (amplicons), and a trimmed Illumina deposit (PRJNA1228250) varies a lot.

**The test.** Among reads carrying the anchor, take the 12-mer 20 bases past it and
measure the share of the most common one (`anchor_downstream_frac`).

- **In an amplicon** the anchor is a primer and what follows is the conserved marker, so
  the share stays high.
- **After a library leader** the reads diverge into random sequence, so it's near 0.

Measured on every benchmark run with an anchor tag (`anchor_frac` ≥ 0.01, not a tandem
repeat):

| Runs | `anchor_downstream_frac` |
|---|---|
| ONT shotgun with leaders: PRJNA854064, PRJEB47445, PRJEB22207 | 0.001–0.005 |
| Amplicons, all platforms (Illumina, Ion Torrent, 454, PacBio, ONT incl. PRJNA1283282 at 0.80) | ≥ 0.16 |

**Rule.**

- The anchor tags reads only if `anchor_downstream_frac` ≥ 0.05, about 10× from each
  side.
- With fewer than 10 anchor reads that have room downstream, the check isn't applied.
- It's the same for every platform and needs no metadata.

**Result.**

- **10 runs fixed, none broken:** PRJNA854064 (9) and PRJEB47445 (1) become shotgun. The
  original 628 runs are unchanged.
- **Parity.** Rust and Python agree on every feature, the new one included
  (`just parity`).
- **Not fixed:**
  - PRJEB42910 (ONT shotgun at 0.22), whose leader-like start is followed by shared
    sequence;
  - plasma cfDNA anchors (PRJEB100700, 0.96): conserved sequence, so not leaders.
    E024's host-dominated status handles those.
- **Caveat.** Batch 2 informed this fix (PRJNA854064 is from it), so batch 2 is now a
  development set. Batch 3 measures.
