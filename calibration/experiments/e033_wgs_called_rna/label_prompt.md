You are reading one study's evidence to say how the library of ONE sequencing run was made. Be conservative: `unclear` is better than a guess.

What nucleic acid went into this run's library?
- rna: RNA (total, rRNA-depleted, viral or host), converted to cDNA.
- dna: DNA, sequenced without amplifying a marker gene. Includes isolate genomes, enriched or whole-genome-amplified DNA, and long reads.
- amplicon: PCR of a marker gene (16S, 18S, ITS or another), sequenced directly.
- both: RNA and DNA deliberately put into one library (for example, total nucleic acid with reverse transcription, then random amplification).
- unclear: the evidence doesn't say, or the study made several kinds of library and nothing ties this run to one of them.

Rules:
- Use the paper that generated the data, not one that reused it.
- If the study made several kinds of library, say which one this run is only if something in the run's metadata (sample name, title, description, protocol, instrument, layout, read length) ties it to that method. Explain the tie in `reason`.
- Archive library fields are often wrong. A word like "WGS" in a title isn't evidence by itself.
- `quote` must be copied character for character from the material below: the one sentence or metadata value that best supports the answer. Leave it empty only for `unclear`.

Reply with JSON only:
{"label": "rna|dna|amplicon|both|unclear", "quote": "...", "doi": "...", "confidence": "high|medium", "reason": "one or two sentences"}
