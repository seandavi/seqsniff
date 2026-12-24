"""The v1 decision rule (issue #8) and the label check (issue #7).

Rules apply in order: low-info, metatranscriptome by LSU (unless ITS primers say amplicon), amplicon, metatranscriptome
by strand, mixed, metatranscriptome by small RNAs, then by random priming, shotgun. Every
verdict comes with the reason that decided it. Thresholds live in thresholds.toml.
"""

from __future__ import annotations

import math
import tomllib
from pathlib import Path
from typing import Any

from .confidence import p_at_least, p_same

THRESHOLDS = Path(__file__).resolve().parents[3] / "thresholds.toml"

# What an archive label claims, as a verdict. Labels not listed make no claim.
LABEL_CLAIMS = {
    "WGS": "shotgun",
    "WGA": "shotgun",
    "AMPLICON": "amplicon",
    "RNA-Seq": "metatranscriptome",
}


def load_thresholds(path: Path = THRESHOLDS) -> dict[str, Any]:
    return tomllib.loads(path.read_text())


def _num(f: dict, k: str, default: float = 0.0) -> float:
    v = f.get(k)
    return default if v is None or v == "" else float(v)


def decide(f: dict, t: dict[str, Any], read_count: int | None = None) -> dict[str, str | float]:
    """Verdict, reason, target and amplicon fraction for one run's features."""
    li, am, mx, rna = t["low_info"], t["amplicon"], t["mixed"], t["metatranscriptome"]
    amp = _num(f, "amplicon_read_frac")
    # Every read-fraction comparison on the way to the verdict, as the chance it keeps its
    # outcome with more reads (confidence.py); p_stable is their product.
    stable: list[float] = []
    n_inf = int(_num(f, "informative_reads"))

    def ge(frac: float, t_: float, n: int = n_inf) -> bool:
        outcome = frac >= t_
        stable.append(p_same(round(frac * n), n, t_, outcome))
        return outcome

    def done(d: dict) -> dict:
        return d | {"p_stable": round(math.prod(stable), 3)}

    out: dict[str, str | float] = {"amplicon_frac": amp, "target": ""}
    if read_count is not None and read_count < li["min_reads"]:
        return done(
            out
            | {
                "verdict": "low-info",
                "reason": f"near-empty: {read_count} reads in the archive",
            }
        )
    if _num(f, "reads_sampled") < li["min_sampled"]:
        return done(
            out
            | {
                "verdict": "low-info",
                "reason": f"only {int(_num(f, 'reads_sampled'))} reads",
            }
        )
    n_sampled = int(_num(f, "reads_sampled"))
    if not ge(_num(f, "informative_frac", 1.0), li["min_informative_frac"], n_sampled):
        return done(
            out
            | {
                "verdict": "low-info",
                "reason": f"{1 - _num(f, 'informative_frac'):.0%} of reads are adapter dimers or have no insert",
            }
        )
    target = str(f.get("target_call") or "")
    # LSU (23S/28S) reads first: amplicon libraries have none (E002), while RNA libraries
    # can be half SSU rRNA, which would otherwise pass for amplicon reads.
    lsu = _num(f, "rrna_lsu_frac")
    amplicon = {
        "verdict": "amplicon",
        "target": target,
        "reason": f"{amp:.0%} of reads look amplicon-derived",
    }
    if ge(lsu, rna["min_lsu_frac"]):
        # ITS2 k-mers are in the LSU sketch, so ITS2 amplicons score as LSU (#86).
        its = _num(f, "primer_ITS_frac")
        if ge(its, am["min_its_primer_frac"]) and ge(amp, am["min_amplicon_frac"]):
            return done(out | amplicon)
        return done(out | {"verdict": "metatranscriptome", "reason": f"{lsu:.1%} LSU rRNA reads"})
    if ge(amp, am["min_amplicon_frac"]):
        return done(out | amplicon)
    mapped, plus = _num(f, "rrna_mapped_reads"), _num(f, "rrna_plus_frac", -1)
    stranded = (
        mapped >= rna["min_mapped_reads"] and abs(plus - 0.5) * 2 >= 1 - rna["max_strand_balance"]
    )
    if mapped >= rna["min_mapped_reads"]:  # strand share in either tail: P(stays as judged)
        k, n, half = round(plus * mapped), int(mapped), (1 - rna["max_strand_balance"]) / 2
        p_tail = p_at_least(k, n, 0.5 + half) + 1 - p_at_least(k, n, 0.5 - half)
        stable.append(p_tail if stranded else 1 - p_tail)
    if stranded:
        return done(
            out
            | {
                "verdict": "metatranscriptome",
                "reason": f"rRNA reads on one strand ({plus:.0%} plus): a stranded RNA library",
            }
        )
    if ge(amp, mx["min_amplicon_frac"]):
        return done(
            out
            | {
                "verdict": "mixed",
                "target": target,
                "reason": f"random read starts, but {amp:.0%} of reads look amplicon-derived",
            }
        )
    # Small RNAs (E018): unstranded, rRNA-depleted RNA libraries have little LSU and
    # balanced strands, but keep tmRNA/6S/RNase P reads, which DNA almost never has.
    srna = _num(f, "srna_frac")
    if ge(srna, rna["min_srna_frac"]):
        return done(
            out
            | {
                "verdict": "metatranscriptome",
                "reason": f"{srna:.1%} small-RNA reads (tmRNA, 6S, RNase P, SRP): an RNA library",
            }
        )
    # Random priming (E031): cDNA made with random hexamers has a fixed base bias at read
    # starts; a library leader (E023) would distort it. p_stable has no term for these: they
    # are scores, not shares of reads.
    gc, hexamer = _num(f, "start_gc_delta"), _num(f, "hexamer_score")
    leader = _num(f, "anchor_frac") >= 0.01 and 0 <= _num(f, "anchor_downstream_frac", -1) < 0.05
    if gc >= rna["min_start_gc_delta"] and hexamer >= rna["min_hexamer_score"] and not leader:
        return done(
            out
            | {
                "verdict": "metatranscriptome",
                "reason": f"read starts show random-hexamer priming (score {hexamer:.2f}): an RNA library",
            }
        )
    return done(
        out
        | {
            "verdict": "shotgun",
            "reason": f"random read starts; {amp:.1%} amplicon-like reads",
        }
    )


def label_check(verdict: str, library_strategy: str) -> str:
    """'' when the archive label agrees or makes no claim; otherwise a short flag."""
    claim = LABEL_CLAIMS.get(library_strategy)
    if claim is None or verdict == "low-info":
        return ""
    return "" if verdict == claim else f"label={library_strategy} verdict={verdict}"
