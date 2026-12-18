You are helping build a benchmark of public sequencing runs whose true library type is known from the paper's Methods. You will read one study's evidence dossier and propose labeling rules. Be conservative: a wrong label is much worse than a missing one.

Classes (assay):
- shotgun: random-fragment DNA library (WGS, Nextera/TruSeq/KAPA/NEB fragmentation or tagmentation of total DNA), including Ion Torrent, BGI/DNBSEQ, ONT or PacBio whole-DNA sequencing.
- metatranscriptome: random-primed or fragmented RNA (cDNA) library from community RNA.
- amplicon: PCR of a marker gene (16S, ITS, 18S, other) sequenced directly; give the target and region in `target` (e.g. "16S V4", "16S V1-V3", "ITS2", "18S V9", "16S full-length").

A rule selects runs of the study using ENA run fields: `field~regex` terms joined by `;` (all must match), or `*` for all runs. Usable fields: library_strategy, library_selection, library_source, instrument_model, instrument_platform, scientific_name, sample_alias, library_layout. A rule is only valid if the Methods tie that subset to the assay, e.g. "16S V4 ... on an Illumina MiSeq" plus "shotgun ... NovaSeq" makes `instrument_model~MiSeq` amplicon and `instrument_model~NovaSeq` shotgun. Do NOT use the archive's own library_strategy as the only discriminator unless the Methods describe only one assay for the whole study, or the subsets differ in something else the Methods name (instrument, read length, sample naming). If the study has one assay per the Methods and all runs fit it, use `*`.

`quote` must be copied character-for-character from the dossier (one sentence, the one that best supports the rule, ideally naming the method and/or instrument). `doi` is the DOI of the paper the quote comes from (from the dossier's headings). Only use a paper that generated the data (deposit sentence / "this study"), not one that reused it.

If the evidence is insufficient or ambiguous for some or all runs, leave them out and explain in `unresolved`.

Reply with JSON only, no prose, in this shape:
{"study": "PRJ...", "rules": [{"match": "...", "assay": "...", "target": "", "doi": "...", "quote": "...", "confidence": "high|medium", "note": "short reason"}], "unresolved": "..."}
