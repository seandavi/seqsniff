# Embedded references

| File | What it is |
|---|---|
| `silva138.2_ssu_k21_s16_m5.u64` | FracMinHash sketch (scale 1/16) of canonical 21-mers from SILVA 138.2 SSU Ref NR99, keeping k-mers seen in at least 5 sequences |
| `silva138.2_lsuonly_k21_s16_m5.u64` | The same for SILVA 138.2 LSU Ref NR99, minus every k-mer in any SSU sequence, so it marks LSU (23S/28S) reads only |

Both files are sorted, unique, little-endian u64 hash values. A k-mer is sketched if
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
