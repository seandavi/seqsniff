# E008: Known controls, PhiX and synDNA

**Question.** Can seqsniff report the share of reads from common controls, PhiX174 and
the synDNA spike-ins of PRJNA870099 (Zaramela et al. 2022), and flag runs that are
mostly control? This is issue #20.

**Method.**

- **References.** PhiX: every canonical 21-mer of NC_001422.1. The synDNA sequences
  were not available in machine-readable form, so `scripts/build_syndna_reference.py`
  derives them from three pure synDNA-pool libraries (SRR21104547, SRR21104544,
  SRR21104540, 40,000 spots each):
  - k-mers seen in at least 20 reads;
  - minus PhiX;
  - minus any k-mer in the first 3,000 reads of the 424 train-split runs from other
    studies (1,499 adapter, primer-dimer and contaminant k-mers).

  That leaves 19,682 k-mers, about what ten 2-kb synDNAs should give.
- **Reads.** A read is a control read if at least 5 of its 21-mers are in the set.
- **Scoring.** We computed `phix_frac` and `syndna_frac` for every benchmark run (v1
  features, first 3,000 reads). The held-out split was never used to build the synDNA
  set, so it measures false positives.

**Result.**

| PRJNA870099 runs | Runs | `syndna_frac` min / median / max |
|---|---|---|
| synDNA pool only (not used to build the set) | 6 | 0.91 / 0.95 / 0.97 |
| synDNA pool only (used to build it) | 3 | 0.93 / 0.96 / 0.97 |
| saliva + synDNA | 12 | 0.11 / 0.31 / 0.42 |
| mock community + synDNA pool | 8 | 0.036 / 0.06 / 0.125 |
| mock community, no synDNA | 4 | 0 / 0.0005 / 0.001 |

- **synDNA.** Pool-only libraries are almost entirely synDNA, so `control_flag` says
  `mostly synDNA`. Saliva and mock runs that had synDNA added get a spike-in share;
  mock runs without it get none. Across the 171 held-out runs of other studies,
  `syndna_frac` never reaches 1% (max 0.2%).
- **PhiX.** PhiX shows up where it is expected:
  - in amplicon runs (27 held-out runs at ≥ 1%, median 3.4%). PhiX is routinely
    spiked into low-diversity amplicon libraries;
  - in near-empty blanks (14 train runs, median 17%, up to 100%), where PhiX
    reads from the same flow cell make up much of what little there is.
- **Saliva.** The 11–42% synDNA in saliva runs is well above the 5% (by DNA mass) the
  Methods describe adding. That's plausible for short synthetic fragments in a
  host-rich sample, but we haven't checked it against the paper's own read counts.

**Decisions.**

- `phix_frac` and `syndna_frac` are features. `control_flag` reports `mostly PhiX`
  or `mostly synDNA` at ≥ 50%, and a spike-in share at ≥ 1%.
- The verdict itself is unchanged: a pure-PhiX blank is already `low-info` by read
  count.
- Not done: a ZymoBIOMICS mock-community sketch. Mock runs aren't flagged as mock yet.
