"""E017: re-search the main thresholds on the expanded benchmark (968 runs).

Same grid idea as E005 (amplicon, mixed and LSU thresholds), on the train split of the
benchmark after E013's additions and E016's anchor gate; held-out counts are reported
for each setting but never used to choose.
Usage (from calibration/): uv run python experiments/e017_threshold_search/run.py
Writes grid.tsv here.
"""

import copy
import itertools
from pathlib import Path

import polars as pl

from seqsniff_cal.decide import decide, load_thresholds

HERE = Path(__file__).parent
rows = pl.read_csv(HERE / "../../../benchmark/features.tsv", separator="\t", infer_schema_length=None).to_dicts()
T = load_thresholds()


def correct(t: dict, split: str) -> int:
    ok = 0
    for r in rows:
        if r["split"] == split:
            rc = r.get("ena_read_count")
            ok += decide(r, t, int(rc) if rc not in (None, "") else None)["verdict"] == r["assay"]
    return ok


res = []
for amp, mix, lsu in itertools.product([0.4, 0.5, 0.6, 0.7], [0.06, 0.08, 0.1, 0.15, 0.2],
                                       [0.015, 0.02, 0.025, 0.03, 0.04, 0.05]):
    t = copy.deepcopy(T)
    t["amplicon"]["min_amplicon_frac"], t["mixed"]["min_amplicon_frac"] = amp, mix
    t["metatranscriptome"]["min_lsu_frac"] = lsu
    shipped = (amp, mix, lsu) == (T["amplicon"]["min_amplicon_frac"], T["mixed"]["min_amplicon_frac"],
                                  T["metatranscriptome"]["min_lsu_frac"])
    res.append({"amp": amp, "mix": mix, "lsu": lsu, "shipped": shipped,
                "train_correct": correct(t, "train"), "heldout_correct": correct(t, "heldout")})
g = pl.DataFrame(res).sort(["train_correct", "shipped"], descending=True)
g.write_csv(HERE / "grid.tsv", separator="\t")
print(g.filter(pl.col("shipped")))
print(g.head(8))
