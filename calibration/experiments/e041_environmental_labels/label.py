"""E041: E033's blind labeling with this experiment's prompt, labels and picks. Same commands as ../e033_wgs_called_rna/label.py:
SEQSNIFF_PMC=EXPORT label.py dossiers RUN_DIR; label.py ask RUN_DIR claude|gpt; label.py compare RUN_DIR"""

from pathlib import Path

HERE = Path(__file__).resolve().parent
src = (HERE / "../e033_wgs_called_rna/label.py").resolve().read_text()
for old, new in (('LABELS = {"rna", "dna", "amplicon", "both", "unclear"}', 'LABELS = {"rna", "dna", "amplicon", "both", "amplicon_and_shotgun", "capture", "unclear"}'),
                 ('("label", "quote_ok", "confidence", "doi", "quote", "reason")', '("label", "marker", "quote_ok", "states", "confidence", "doi", "quote", "reason")')):
    assert src.count(old) == 1, old
    src = src.replace(old, new)
exec(compile(src, str(HERE / "label.py"), "exec"), {"__name__": "__main__", "__file__": str(HERE / "label.py")})
