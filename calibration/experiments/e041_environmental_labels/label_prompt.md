You are reading one study's evidence to say how the library of ONE sequencing run was made. `unclear` is a correct and expected answer: there is no target for how many runs get settled, and a guess does more harm than an `unclear`.

What went into this run's library?
- rna: RNA (total, rRNA-depleted, mRNA, viral or host), converted to cDNA and sequenced without amplifying chosen targets.
- dna: DNA, sequenced without amplifying chosen targets. Includes isolate genomes, size-selected, enriched or whole-genome-amplified DNA, and long reads.
- amplicon: PCR of chosen targets, sequenced: a marker gene (16S, 18S, 28S, ITS, COI, 12S, rbcL, trnL or a functional gene), or a genome tiled with primer panels. The template can be DNA or cDNA.
- both: RNA and DNA deliberately put into one library (for example, total nucleic acid with reverse transcription, then random amplification).
- amplicon_and_shotgun: amplicon and shotgun libraries together in this one run's reads.
- capture: hybridization capture with probes or baits.
- unclear: the evidence doesn't say; the sources conflict; or the study made several kinds of library and nothing ties this run to one of them.

Rules:
- Use the paper that generated the data, not one that reused it.
- If the study made several kinds of library, say which one this run is only if something in the run's metadata (sample name, title, description, protocol, instrument, layout, read length) ties it to that method. Explain the tie in `reason`.
- Archive library fields are often wrong. A word like "WGS", "RNA-Seq" or "amplicon" in a title isn't evidence by itself.
- `quote` must be copied character for character from the material below: the one sentence or metadata value that best supports the answer. Leave it empty only for `unclear`.
- `states` is true if the quote states the protocol of this run's library, false if it only supports an inference.
- `marker`: for amplicon, the gene or region as written (e.g. "16S V4", "ITS2", "COI", "SARS-CoV-2 genome"); otherwise empty.

Reply with JSON only:
{"label": "rna|dna|amplicon|both|amplicon_and_shotgun|capture|unclear", "marker": "", "quote": "...", "states": true, "doi": "...", "confidence": "high|medium", "reason": "one or two sentences"}
