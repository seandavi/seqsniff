# seqsniff manuscript

`just render` builds HTML, PDF and Word files in `_output/`. Text is in `index.qmd`.
`build.py` writes the figures and `_variables.yml` from the committed benchmark tables;
the text reads its numbers from there, so rerun it when a table changes. `[PENDING ...]`
in the text marks what isn't done yet. Target: bioRxiv, then *GigaScience* (Technical Note).
