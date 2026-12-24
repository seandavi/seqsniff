# Check read-start chemistry before trusting LSU alone

**Proposal.** Leave low-info, amplicon and mixed verdicts alone. For a shipped shotgun call, rescue RNA on either a random-priming footprint or joint host rRNA enrichment. For a shipped LSU-based RNA call, switch to shotgun on a strong tagmentation footprint **only** if the shipped strand and small-RNA tests and the new host test all fail. Ignore both start tests if E023 detects a common leader followed by diverse sequence.

* **`hexamer_gc_delta`**: GC in cycles 1–6 minus the larger of GC in 7–12 or 16–30. GC-rich random hexamers can anneal more stably during cDNA synthesis; compare within the library to remove organism GC and require a local pulse, not just an AT dip. This needs neither strandedness nor residual rRNA.
* **`palindrome9`**: subtract the 16–30 background from each cycle's A/C/G/T frequencies. Project the first nine cycles onto their reverse complement (dot product divided by vector length; zero for no bias). Tn5's nine-base stagger can leave a strong symmetric preference in double-stranded libraries. It is counterevidence to LSU alone, **not proof of DNA**: cDNA can also be tagmented. Both start tests count distinct inserts, using the second half of the shipped 30-cycle window as background.
* **`host_rrna_floor`**: smaller of the read fractions matching human 18S and 28S (RefSeq NR_003286/7 via UCSC; provenance in `features.py`). First exact 32-mer hit, either strand, once per read; 32 fills one packed u64. Both subunits are abundant in total RNA but occupy little human genomic DNA. Requiring both guards against single-marker libraries. Conserved sequences need not be human.

`fit` sweeps positive cutoffs separately, maximizing net corrections with equal total weight per study-assay stratum. It takes midpoints, preferring stricter ties, and disables a test without gain. All-data illustrative cutoffs: GC 0.0558, palindrome 0.231, host 0.00156. Six-worker `uv run features.py --panel ../shared/reads` uses two local FASTAs (6,963 bytes). Python extraction averaged 47 ms CPU/run including gzip (p95 88 ms; max 493 ms); Rust and end-to-end cost untested.

## Leave one study out

```
new features: ['hexamer_gc_delta', 'palindrome9', 'host_rrna_floor']; missing for 0 runs
accuracy 1293/1330 (0.972) | shipped rule 1242/1330 (0.934)
  recall amplicon           368/369 (0.997)      shipped rule 368/369 (0.997)
  recall low-info           59/59 (1.000)        shipped rule 59/59 (1.000)
  recall metatranscriptome  146/149 (0.980)      shipped rule 119/149 (0.799)
  recall mixed              5/6 (0.833)          shipped rule 5/6 (0.833)
  recall shotgun            715/747 (0.957)      shipped rule 691/747 (0.925)
false RNA calls: 3 runs in 2 studies | shipped rule 27 in 5
mean RNA recall per study 0.978 | shipped rule 0.787
studies whose score changed (study, true class, runs, shipped rule right, proposal right):
  PRJEB21872 {'shotgun': 12} 3 -> 12
  PRJNA1195215 {'shotgun': 12} 9 -> 10
  PRJNA400628 {'shotgun': 24} 14 -> 19
  PRJNA528960 {'shotgun': 12, 'amplicon': 12} 15 -> 24
  PRJNA687136 {'metatranscriptome': 12} 0 -> 12
  PRJNA716119 {'metatranscriptome': 15} 14 -> 15
  PRJNA727609 {'amplicon': 10, 'low-info': 2, 'metatranscriptome': 12} 16 -> 24
  PRJNA752873 {'metatranscriptome': 10} 6 -> 9
  PRJNA922078 {'metatranscriptome': 12} 8 -> 11
```

**Where it holds up.** GC rescued 24 runs across four studies, but 20 were in just PRJNA687136 and PRJNA727609. Host rescued six (two also passed GC); all four host-only gains were PRJNA752873. The palindrome check removed 24 false calls across four studies, but lost SRR15372564 (balanced 16S, strong symmetry, no host support). SRR35867606 remained a false call despite symmetry: both host markers exceed 3%. Neither conflict establishes a bad label. The other misses were already amplicon and low-info.

**Limits.** Poly-A/T tracts and strand imbalance also occurred in DNA. Human splice-junction 32-mers were abundant in PRJNA922078 but sparse in PRJNA752873. Raw palindrome dot product was sensitive to bias magnitude; a two-window GC contrast alone promoted a shotgun run. Recomputing just the new features on alternating informative reads with frozen folds changed one call (ERR11008982 on one half). GC-biased DNA priming, clipped starts, nonhuman hosts and tagmented cDNA are risks. I explored feature definitions on this panel; the folds hold out thresholds, not idea selection. No independent cohort, second mates or experimental label checks. Test new kits before shipping.
