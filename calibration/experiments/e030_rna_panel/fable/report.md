# A better RNA signal for seqsniff: report (fable)

## Proposal

Three features and three edits to the RNA steps of the ordered rule; nothing else changes.

| Feature | Biology | Use in the rule |
|---|---|---|
| `ssu_flank_reads` | An rRNA gene has flanks; a mature rRNA stops at its end. Reads with a 21-mer from the last 40 nt of SSU rRNA (Rfam, three domains) that run 20+ bases past the end into sequence that is neither rRNA nor a homopolymer. | LSU step: 2% LSU is not RNA if there are ≥3 flank reads and they are ≥ `min_flank_share` of what DNA of that read length gives (geometry: `ssu_reads·2(L−40)/(1462+L)`), unless one of the two below says RNA. |
| `hexamer_score` | Random-hexamer priming of cDNA leaves a fixed base bias in read cycles 2-13, whatever the organism. Non-negative fit of three start signatures (hexamer, Tn5, enzymatic fragmentation; each the median of public runs outside dev); hexamer weight × R². | New last step: score ≥ `min_hexamer_score` → RNA. |
| `euk_srna_frac` | 7SL (S domain), 7SK, RNase P/MRP, U1-U3: abundant in host total RNA, single-copy in DNA. Same sketch scheme as `srna_frac`, from Rfam seeds. | Small-RNA step tests `srna_frac + euk_srna_frac`; threshold as shipped. |

Fitted in `fit`: `min_flank_share` (0.10 in 79 of 81 folds; 0.11, 0.18) and `min_hexamer_score`
(0.40 in 80 folds, 0.36 in one: 1.25 × the highest DNA score). Fixed: 3 flank reads, 20-base
flank, the 1.25 margin. Added reference data: 170 kB. With the new features switched off,
`proposal.decide` reproduces all 1,330 shipped verdicts.

## evaluate.py, each study held out

```
accuracy 1265/1330 (0.951) | shipped rule 1242/1330 (0.934)
  recall amplicon           368/369 (0.997)      shipped rule 368/369 (0.997)
  recall low-info           59/59 (1.000)        shipped rule 59/59 (1.000)
  recall metatranscriptome  132/149 (0.886)      shipped rule 119/149 (0.799)
  recall mixed              5/6 (0.833)          shipped rule 5/6 (0.833)
  recall shotgun            701/747 (0.938)      shipped rule 691/747 (0.925)
false RNA calls: 5 runs in 4 studies | shipped rule 27 in 5
mean RNA recall per study 0.876 | shipped rule 0.787
studies whose score changed (study, true class, runs, shipped rule right, proposal right):
  PRJEB21872 {'shotgun': 12} 3 -> 11
  PRJNA528960 {'shotgun': 12, 'amplicon': 12} 15 -> 17
  PRJNA687136 {'metatranscriptome': 12} 0 -> 9
  PRJNA716119 {'metatranscriptome': 15} 14 -> 15
  PRJNA922078 {'metatranscriptome': 12} 8 -> 11
```

One change at a time (`checks/ablate.py`): flank veto alone, 27 → 5 false RNA calls, no RNA run
lost; hexamer alone, 119 → 132 RNA runs; small RNAs alone, 119 → 122. **`euk_srna_frac` changes
no dev verdict once hexamer is in**: its three runs also pass hexamer (0.44-0.62, cut 0.40). It
holds them with more room: 2.8-7.9% against a DNA maximum of 0.1%.

## Which gains rest on one study

- **Hexamer: 9 of 13 dev runs are PRJNA687136** (SARS-CoV-2 RNA, BGI), scoring 0.21-0.63 where
  the other dev RNA with the signature scores 0.45-1.25. The other four are in two studies.
- **Small RNAs: one study** (PRJNA922078, nasal swabs).
- **Flank veto: 22 runs in four studies**, but only PRJEB21872 (8) and one PRJNA1195215 run are
  plain DNA (share 0.5-1.6). The other 13 are PRJNA400628 and PRJNA528960 (see labels).

So I drew **137 fresh ENA runs, one per study, none in dev** (first 3,000 reads; archive label
as truth; taken by rank, `ref/fresh/picked.tsv`) and ran the shipped feature code and both rules
with cuts fitted on dev. Labeled metatranscriptomic, 60 studies: **43 → 52 called RNA**; eight of
the nine gains are hexamer (0.48-0.84), one is small RNAs only (4.7%). Labeled metagenomic WGS,
77 studies: 1 → 1 false RNA call, the same run (LSU 23%, no flank read in 221 SSU reads: likely
RNA). Highest hexamer score on fresh DNA 0.30; dev 0.32; the 40 public DNA signature runs 0.24.
The fresh set is not blind for the veto: with a 12-base flank it vetoed one fresh RNA run on four
13-19-base "flanks" that began AAAA, and I raised the minimum to 20 (dev result unchanged).

## Tried and dropped

- **Coding-strand asymmetry** for stranded libraries: codon-phase purine skew is zero even in
  fully stranded runs; plain purine skew fires on ONT, BGI and other DNA.
- **Bacterial LSU ends** as flank anchors: 30% of 23S 3'-end reads in one RNA study ran past
  the Rfam end (3' trailers).
- **Flanks without the rRNA check**: in two RNA studies half the flank reads were chimeras into
  other rRNA (34 of 62; DNA 2 of 604). Without the check the veto cost 4 RNA runs.
- **Sketch from Rfam "full" families**: 7SL hits are mostly Alu; 14-23% of reads of human DNA
  fired. With seeds and the S domain of 7SL: 0.1% at most.
- **"rRNA without flanks is RNA"** at lower LSU, for the CSF runs: SSU counts are too dirty
  (amplicon carry-over, poly-G) to read an absence of flanks.
- **Length-corrected `srna_frac`** for 51-bp reads (two sampled k-mers per read: 58% chance):
  two more PRJNA727609 runs, at 1.00% and 1.36% against a cut of 1%. Not included.

## Labels and features the reads disagree with

- **PRJNA400628, PRJNA528960** ("shotgun", 14 shipped false RNA calls): up to 70% of reads are
  rRNA, and 0.17-1.07 of the SSU reads are genes: mixtures. (PRJNA400628 is titled *E. coli*
  genome; under 10% of its non-rRNA reads match K-12.) The fitted flank cut (0.10) rests on
  them: fixed at 1/3 it leaves 10 false RNA calls, at 1/2, 14.
- **PRJNA752873** (CSF, 4 RNA runs still missed): 9-13% Alu reads, not one host small-RNA read
  (the other host study: 0.5-8%), 2-4% rRNA. They read as human DNA with a little RNA.
  **PRJNA727609** (8 missed): 5 show no rRNA, small RNA or hexamer signature at all.
- **Remaining false RNA calls (5)**: two have 1-2 flank reads, under the floor of 3; three have
  none. In SRR35865974, 187 of 210 SSU reads start with the 341F primer: amplicon carry-over.
- **`rrna_ssu_frac` counts poly-G and poly-A reads**: the SSU sketch holds both 21-mers
  (`checks/polyg.py`). PRJEB100700's 3-10% "SSU" tracks its 2-8% poly-G reads.

## How it could break

- Hexamer: random-primed DNA (SISPA, some WGA kits) would score like RNA; none in dev. Enzymatic
  fragmentation reaches 0.3, so the cut has 1.25-1.7× room; unconstrained fits let ONT adapter
  starts score 1.1 (now 0.2). Trimmed, Tn5 or ligation RNA libraries score 0: no gain there.
  About 70% of fresh RNA runs score ≥ 0.4.
- Flank veto: an RNA library with much DNA or pre-rRNA and no hexamer or small-RNA evidence is
  lost (two fresh RNA runs had shares of 0.12 and 0.28; both had hexamer). SSU ends absent from
  Rfam, or reads under about 60 bases, give no flank reads: the shipped behavior, not a new error.
- Two fresh RNA runs (small RNAs 11%; hexamer 0.82) stay "mixed": that step comes first. Moving
  the evidence step above it leaves every dev score as it is; it is not in the proposal.

## Not checked

The Rust port and its timing; `p_stable` for the new comparisons; long-read or second-mate RNA
(none in dev); other sampling depths; whether archive labels in the fresh set are right.
