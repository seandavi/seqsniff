# Embedded references

| File | What it is |
|---|---|
| `silva138.2_ssu_k21_s16_m5.u64` | FracMinHash sketch (scale 1/16) of canonical 21-mers from SILVA 138.2 SSU Ref NR99, keeping k-mers seen in at least 5 sequences |
| `rfam15.2_srna_k21_s16.u64` | FracMinHash sketch (scale 1/16, k = 21, same hash) of the Rfam 15.2 bacterial small-RNA families tmRNA (RF00023), 6S (RF00013), RNase P A and B (RF00010, RF00011) and small SRP (RF00169), with homopolymer runs of 8+ masked; the `srna_frac` signal (E018). Rebuild: `uv run python scripts/write_srna_reference.py RFAM_FASTA_DIR ../reference` from `calibration/`, with `RFxxxxx.fa.gz` from https://ftp.ebi.ac.uk/pub/databases/Rfam/15.2/fasta_files/ |
| `silva138.2_lsuonly_k21_s16_m5.u64` | The same for SILVA 138.2 LSU Ref NR99, minus every k-mer in any SSU sequence, so it marks LSU (23S/28S) reads only |

| `start_signatures.tsv` | Base enrichment at read cycles 1-13 (log2 over the read body) for random-hexamer cDNA (29 public RNA-Seq runs, 10 species), Tn5 tagmentation (24 runs) and enzymatic fragmentation (16 runs), each the median over runs outside the benchmark; the `hexamer_score` signal (E030, E031). Built by `calibration/experiments/e030_rna_panel/fable/build_start_signatures.py` |
| `ecoli_16S.fa` | E. coli K-12 MC4100 16S rRNA (SILVA 138.2 HG738867.3353849.3355390), the coordinate system for 16S regions (E004) |
| `phix174_k21.u64` | Every canonical 21-mer of the PhiX174 genome (NC_001422.1, circular) |
| `syndna_k21_derived.u64` | Canonical 21-mers of the synDNA spike-ins (Zaramela et al. 2022, doi:10.1128/msystems.00447-22), **derived from reads**: k-mers seen in at least 20 of 120,000 reads from three pure synDNA-pool libraries (PRJNA870099: SRR21104547, SRR21104544, SRR21104540), minus PhiX, minus any k-mer in the first 3,000 reads of train-split benchmark runs from other studies (`calibration/scripts/build_syndna_reference.py`, E008). The published synDNA sequences were not available in machine-readable form; if they become available, use them instead |

The two SILVA files are sorted, unique, little-endian u64 hash values. A k-mer is sketched if
`splitmix64(canonical_2bit(kmer)) < 2^64 / 16`. The hash and encoding are defined in
`calibration/src/seqsniff_cal/rrna.py`, and the Rust port must match them bit for bit.
The sizes and thresholds were chosen in experiment E002.

Rebuild them with:

```sh
cd calibration
uv run python scripts/build_rrna_counts.py SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz silva_SSU_s8.npz
uv run python scripts/build_rrna_counts.py SILVA_138.2_LSURef_NR99_tax_silva.fasta.gz silva_LSU_s8.npz
uv run python scripts/write_rrna_reference.py DIR_WITH_NPZ ../reference
```

**Attribution.** These files are derived from the SILVA ribosomal RNA database, release
138.2 (Quast et al. 2013, *Nucleic Acids Res.* 41:D590–D596, doi:10.1093/nar/gks1219;
https://www.arb-silva.de), which is licensed under CC BY 4.0.

The small-RNA sketch is derived from Rfam 15.2 (Ontiveros-Palacios et al., "Rfam 15: RNA
families database in 2025", *Nucleic Acids Res.*, doi:10.1093/nar/gkae1023;
https://rfam.org), whose data are released under CC0.
