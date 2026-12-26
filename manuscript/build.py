# /// script
# requires-python = ">=3.11"
# dependencies = ["polars>=1", "matplotlib>=3.9"]
# ///
"""Make the manuscript's figures and _variables.yml (numbers used in the text) from the
committed benchmark and experiment tables. Run: just build (or uv run build.py)."""

import json
import random
from math import sqrt
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import polars as pl

HERE = Path(__file__).resolve().parent
EXP = HERE.parent / "calibration" / "experiments"
CLAIM = {"WGS": "shotgun", "WGA": "shotgun", "AMPLICON": "amplicon", "RNA-Seq": "metatranscriptome"}
TIERS = ["clear", "near-threshold", "conflicting", "unlike-training"]
COLOR = {"shotgun": "#0072B2", "amplicon": "#D55E00", "metatranscriptome": "#009E73",
         "mixed": "#CC79A7", "low-info": "#999999"}


def tsv(path: Path) -> pl.DataFrame:
    return pl.read_csv(path, separator="\t", infer_schema_length=None)


runs = tsv(EXP / "e025_batch3/runs.tsv").with_columns(
    ok=pl.col("verdict") == pl.col("assay"),
    claim=pl.col("strategy").replace_strict(CLAIM, default=None))
b3 = runs.filter(pl.col("origin") == "batch3")
b2 = runs.filter(pl.col("origin") == "batch2")
boot = {r["stat"]: r for r in tsv(EXP / "e025_batch3/batch3_bootstrap.tsv").to_dicts()}


def pct(x: float) -> str:
    return f"{100 * x:.1f}%"


def flags(d: pl.DataFrame) -> tuple[int, int]:
    """Label flags as the tool raises them (low-info never flags), and how many are right."""
    f = d.filter(pl.col("claim").is_not_null() & ~pl.col("assay").eq("low-info")
                 & ~pl.col("verdict").eq("low-info") & (pl.col("claim") != pl.col("verdict")))
    return f.height, f.filter(pl.col("claim") != pl.col("assay")).height


def ci(stat: str) -> str:
    return f"{pct(boot[stat]['lo95'])} to {pct(boot[stat]['hi95'])}"


MIN_STUDIES = 10  # fewer than this: the text gives counts, not an interval


def boot_ci(d: pl.DataFrame, col: str = "ok", seed: int = 5) -> tuple[float, float]:
    """95% interval of a mean over runs, from 2,000 bootstrap resamples of studies."""
    by = [g[col].to_list() for _, g in d.sort("run_accession").group_by("study_accession", maintain_order=True)]
    assert len(by) >= MIN_STUDIES, f"{len(by)} studies: too few for an interval"
    rng, means = random.Random(seed), []
    for _ in range(2000):
        x = [v for _ in by for v in rng.choice(by)]
        means.append(sum(x) / len(x))
    means.sort()
    return means[50], means[1949]


def acc_ci(d: pl.DataFrame) -> str:
    lo, hi = boot_ci(d)
    return f"{pct(lo)} to {pct(hi)}"


def points(x: float) -> str:
    return f"{100 * x:+.1f}".replace("-", "\u2212")


def wilson(k: int, n: int) -> str:
    p, c = k / n, 1.96**2 / n
    w = 1.96 * sqrt(p * (1 - p) / n + c / n / 4)
    return f"{pct((p + c / 2 - w) / (1 + c))} to {pct((p + c / 2 + w) / (1 + c))}"


RNA = "metatranscriptome"
bench = tsv(HERE.parent / "benchmark/labels.tsv")
b4 = tsv(EXP / "e027_vertebrates/runs.tsv")
boot4 = {r["stat"]: r for r in tsv(EXP / "e027_vertebrates/bootstrap.tsv").to_dicts()}
b5 = tsv(EXP / "e031_priming/runs.tsv").with_columns(ok=pl.col("with_priming") == pl.col("assay"))
rna5, other5 = b5.filter(pl.col("assay") == RNA), b5.filter(pl.col("assay") != RNA)
forest = {(r["set"], r["assay"]): r["forest"] for r in tsv(EXP / "e029_random_forest/scores.tsv").to_dicts()}
rf = tsv(EXP / "e029_random_forest/runs.tsv").with_columns(
    gain=(pl.col("forest") == pl.col("assay")).cast(pl.Int8) - (pl.col("rule") == pl.col("assay")).cast(pl.Int8))
wgs = tsv(EXP / "e033_wgs_called_rna/scored.tsv").filter(pl.col("verdict") == RNA)
w = dict(wgs.group_by("label").len().iter_rows())
known = wgs.height - w["unclear"]
ra = dict(tsv(EXP / "e035_rnaseq_called_amplicon/summary.tsv").iter_rows())
ras = tsv(EXP / "e035_rnaseq_called_amplicon/studies.tsv")
wide = ras.filter(pl.col("study_wide"))
text = dict(wide.group_by("study_text").agg(pl.col("called_amplicon").sum()).iter_rows())
n_amp, n_wide = ra["called_amplicon"], wide["called_amplicon"].sum()
b4_mis = b4.filter(pl.col("mislabeled"))
err = b3.filter(~pl.col("ok"))
clear = b3.filter(pl.col("tier") == "clear")
rest = b3.filter(pl.col("tier") != "clear")
nflag, ntrue = flags(b3)
wa = b3.filter((pl.col("claim") == "shotgun") & (pl.col("verdict") == "amplicon"))
assert abs(b3["ok"].mean() - boot["accuracy"]["point"]) < 1e-3
V: dict[str, object] = {
    "runs": f"{bench.height:,}", "studies": bench["study_accession"].n_unique(),
    "b4_runs": b4.height, "b4_studies": b4["study_accession"].n_unique(), "b4_acc": pct(b4["ok"].mean()),
    "b4_acc_ci": f"{pct(boot4['accuracy']['lo95'])} to {pct(boot4['accuracy']['hi95'])}",
    "b4_mis": b4_mis.height, "b4_mis_studies": b4_mis["study_accession"].n_unique(),
    "b4_mis_flagged": b4_mis.filter(pl.col("flag")).height,
    "b5_runs": b5.height, "b5_studies": b5["study_accession"].n_unique(), "b5_acc": pct(b5["ok"].mean()),
    "b5_acc_ci": acc_ci(b5), "b5_rna": rna5.height, "b5_rna_studies": rna5["study_accession"].n_unique(),
    "b5_rna_ok": int(rna5["ok"].sum()), "b5_rna_before": rna5.filter(pl.col("shipped") == RNA).height,
    "b5_rna_rec": pct(rna5["ok"].mean()), "b5_other": other5.height,
    "b5_false_rna": other5.filter(pl.col("with_priming") == RNA).height,
    "rf_b3": pct(forest["batch3", "all"]), "rf_b4": pct(forest["batch4", "all"]),
    "wgs_called": wgs.height, "wgs_known": known, "wgs_rna": w["rna"], "wgs_both": w["both"], "wgs_dna": w["dna"],
    "wgs_amp": w["amplicon"], "wgs_unclear": w["unclear"], "wgs_rna_ci": wilson(w["rna"], known),
    "wgs_rna_pct": pct(w["rna"] / known), "wgs_any": w["rna"] + w["both"], "wgs_any_ci": wilson(w["rna"] + w["both"], known),
    "ra_labeled": f"{ra['rnaseq_labeled']:,}", "ra_labeled_st": f"{ra['rnaseq_studies']:,}", "ra_called": f"{n_amp:,}",
    "ra_called_pct": pct(n_amp / ra["rnaseq_labeled"]), "ra_wide": f"{n_wide:,}", "ra_wide_pct": pct(n_wide / n_amp),
    "ra_wide_st": f"{wide.height:,}", "ra_top": f"{ras['called_amplicon'].max():,}",
    "ra_ssu_pct": pct(ra["ssu_half"] / n_amp), "ra_starts_pct": pct(ra["starts_below_0.2"] / n_amp),
    "ra_cc_pct": pct(ra["crosscheck_confident_amplicon"] / n_amp), "ra_suspect": ra["suspect_random_starts_no_primer"],
    "ra_marker_pct": pct(text["marker gene"] / n_wide), "ra_dna_pct": pct(text["DNA, no marker gene"] / n_wide),
    "ra_rna_pct": pct(text["RNA only"] / n_wide), "ra_silent_pct": pct(text["silent"] / n_wide),
    "b3_runs": b3.height, "b3_studies": b3["study_accession"].n_unique(),
    "b3_correct": int(b3["ok"].sum()), "b3_acc": pct(b3["ok"].mean()), "b3_acc_ci": ci("accuracy"),
    "b3_errors": err.height, "b3_clear": clear.height, "b3_clear_cov": pct(clear.height / b3.height),
    "b3_clear_cov_ci": ci("clear_coverage"), "b3_clear_errors": int((~clear["ok"]).sum()),
    "b3_clear_err": pct((~clear["ok"]).mean()), "b3_clear_err_ci": ci("clear_error"),
    "b3_rest": rest.height, "b3_rest_errors": int((~rest["ok"]).sum()), "b3_rest_err": pct((~rest["ok"]).mean()),
    "b3_flags": nflag, "b3_flags_true": ntrue, "b3_wgs_amp": wa.height,
    "b3_wgs_amp_true": wa.filter(pl.col("assay") == "amplicon").height,
    "b2_runs": b2.height, "b2_studies": b2["study_accession"].n_unique(), "b2_acc": pct(b2["ok"].mean()), "b2_acc_ci": acc_ci(b2),
    "sg_rec_ci": acc_ci(b3.filter(pl.col("assay") == "shotgun")), "b5_rna_rec_ci": acc_ci(rna5),
    "b3_rest_err_ci": acc_ci(rest.with_columns(ok=~pl.col("ok"))),
}
for s in ("batch3", "batch4"):
    x = rf.filter(pl.col("set") == s)
    lo, hi = boot_ci(x, "gain")
    V |= {f"rf_{s[0]}{s[-1]}_gain": points(x["gain"].mean()), f"rf_{s[0]}{s[-1]}_gain_ci": f"{points(lo)} to {points(hi)}"}
for a, k in [("shotgun", "sg"), ("amplicon", "amp"), ("metatranscriptome", "mt"), ("low-info", "li")]:
    x = b3.filter(pl.col("assay") == a)
    V |= {f"{k}_n": x.height, f"{k}_ok": int(x["ok"].sum()), f"{k}_st": x["study_accession"].n_unique(),
          f"{k}_rec": pct(x["ok"].mean())}
(HERE / "_variables.yml").write_text(
    "# Generated by build.py; don't edit.\n" + "".join(f"{k}: {json.dumps(str(v))}\n" for k, v in V.items()))

FIG = HERE / "figures"
FIG.mkdir(exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})


def save(fig, name: str) -> None:
    fig.savefig(FIG / f"{name}.png", dpi=300, bbox_inches="tight", metadata={"Software": None})
    plt.close(fig)


# 1. The two main read fractions, batch 3, by true class.
fig, ax = plt.subplots(figsize=(6, 4))
for a, c in COLOR.items():
    for ok, mark in [(True, "o"), (False, "x")]:
        x = b3.filter((pl.col("assay") == a) & (pl.col("ok") == ok))
        if x.height:
            ax.scatter(x["amplicon_read_frac"], x["rrna_lsu_frac"].clip(lower_bound=1e-4), s=16, marker=mark, color=c,
                       alpha=0.7, linewidths=0.9, label=f"{a}, {'agrees' if ok else 'differs'} ({x.height})")
ax.set_yscale("log")
ax.axhline(0.02, color="k", lw=0.7, ls="--")
for t in (0.1, 0.5):
    ax.axvline(t, color="k", lw=0.7, ls=":")
ax.set(xlabel="Reads that look amplicon-derived (fraction)", ylabel="LSU rRNA reads (fraction; 0 drawn at 0.0001)")
ax.legend(loc="center left", bbox_to_anchor=(1, 0.5), fontsize=8)
save(fig, "features")

# 2. Mixtures: estimated against true amplicon share.
m = tsv(EXP / "e003_mixtures/summary.tsv")
fig, ax = plt.subplots(figsize=(4.8, 4))
for (kind,), g in sorted(m.group_by("donor_kind")):
    g = g.sort("true_frac")
    lo, hi = g["est_med"] - g["est_q05"], g["est_q95"] - g["est_med"]
    ax.errorbar(g["true_frac"], g["est_med"], yerr=[lo, hi], marker="o", ms=3, lw=0.9, capsize=2, label=kind)
ax.plot([0, 0.7], [0, 0.7], color="k", lw=0.7, ls="--", label="equal")
ax.set(xlabel="True amplicon fraction", ylabel="Estimated fraction (median, 5th to 95th percentile)")
ax.legend(fontsize=7.5)
save(fig, "mixtures")

# 3. Tiers on batch 3: how many runs, and how many wrong.
fig, ax = plt.subplots(figsize=(6, 2.4))
for i, t in enumerate(TIERS):
    x = b3.filter(pl.col("tier") == t)
    bad = int((~x["ok"]).sum())
    ax.barh(i, x.height - bad, color="#56B4E9", label="agrees with protocol" if i == 0 else None)
    ax.barh(i, bad, left=x.height - bad, color="#D55E00", label="differs" if i == 0 else None)
    ax.text(x.height + 5, i, f"{bad} of {x.height} differ", va="center", fontsize=8)
ax.set_yticks(range(4), TIERS)
ax.invert_yaxis()
ax.set(xlabel="Runs", xlim=(0, 530))
ax.legend(loc="lower right")
save(fig, "tiers")
print((HERE / "_variables.yml").read_text())
