"""E033: settle the models' disagreements, blind to the calls. Writes labels.tsv.

One reading throughout: an RNA virus recovered from a library shows that RNA went in, and a DNA virus that DNA
went in; a study title or a DNA library kit alone settles nothing.
"""

from pathlib import Path

import polars as pl

HERE = Path(__file__).parent
SETTLED = {
    "ERR14720475": ("unclear", "only a correction notice; no Methods"),
    "SRR35001646": ("both", "random-hexamer reverse transcription, and DNA viruses from the same libraries"),
    "SRR12213162": ("both", "RNA (norovirus) and DNA (papilloma-, anello-) viruses from the same libraries"),
    "SRR15465715": ("dna", "virus-enriched arm, Nextera, unamplified; no reverse transcription described"),
    "SRR34630980": ("both", "total viral nucleic acid, SISPA, an RNA virus genome recovered"),
    "SRR32544823": ("both", "one library type; 26 RNA and 33 DNA virus families recovered"),
    "SRR5806891": ("dna", "sample name separates WGS from the study's virome, 16S and ITS libraries"),
    "SRR9070026": ("unclear", "capture library; its input isn't stated"),
    "SRR8842522": ("rna", "dengue genomes recovered; DNase-treated samples"),
    "SRR31660458": ("both", "as SRR35001646, same protocol"),
    "SRR30948934": ("rna", "COVIDSeq, which starts with reverse transcription; RNA phage control"),
    "SRR18800340": ("rna", "sample is human pegivirus, an RNA virus"),
    "ERR9661406": ("dna", "TruSeq DNA from fecal DNA; one library type"),
    "SRR12285301": ("unclear", "titles only; no Methods"),
    "SRR9967730": ("both", "total nucleic acid into an RNA library kit"),
    "SRR17239175": ("both", "total nucleic acid with random-primed reverse transcription"),
    "ERR14718373": ("both", "fecal virome arm: total nucleic acid, reverse-transcribed and amplified"),
    "SRR12748312": ("rna", "Lassa virus genome"),
    "SRR10853106": ("unclear", "the paper gives this accession to both its DNA and its RNA data"),
}
t = pl.read_csv(HERE / "model_labels.tsv", separator="\t", infer_schema_length=None)
rows = []
for r in t.to_dicts():
    run, agree = r["run_accession"], r["claude_label"] == r["gpt_label"]
    assert agree != (run in SETTLED), run
    label, why = (r["claude_label"], r["claude_reason"]) if agree else SETTLED[run]
    rows.append({"study_accession": r["study_accession"], "run_accession": run, "label": label,
                 "by": "both models" if agree else "agent (claude-code), blind", "reason": why,
                 # a quote only from a model that gave this label; other settled labels rest on `reason`
                 "quote": next((r[f"{m}_quote"] for m in ("claude", "gpt") if r[f"{m}_label"] == label), None)})
d = pl.DataFrame(rows)
d.write_csv(HERE / "labels.tsv", separator="\t")
print(d.group_by("label").len())
