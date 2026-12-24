"""Two shotgun rescues and a check on otherwise uncorroborated LSU calls."""
from collections import Counter, defaultdict
from math import inf

import baseline_rule

RNA = "metatranscriptome"
DNA = "shotgun"
T = baseline_rule.T["metatranscriptome"]


def has_leader(r):
    # Reuse signals.py's E023 shared-anchor / diverse-downstream test.
    return r["anchor_frac"] >= 0.01 and 0 <= r["anchor_downstream_frac"] < 0.05


def check_tagmentation(r, host):
    stranded = (
        r["rrna_mapped_reads"] >= T["min_mapped_reads"]
        and 2 * abs(r["rrna_plus_frac"] - 0.5) >= 1 - T["max_strand_balance"]
    )
    return (
        r["rrna_lsu_frac"] >= T["min_lsu_frac"]
        and r["srna_frac"] < T["min_srna_frac"]
        and not stranded
        and r["host_rrna_floor"] < host
        and not has_leader(r)
    )


def fit(rows):
    shipped = baseline_rule.fit(rows)
    sizes = Counter((r["study"], r["assay"]) for r in rows)

    def cutoff(examples, feature, target):
        # Sweep positive scores from strongest down. Each study-assay stratum
        # has unit weight. Keep the stricter split on ties, or abstain.
        changes = defaultdict(float)
        for r in examples:
            if r[feature] > 0:
                sign = 1 if r["assay"] == target else -1
                changes[r[feature]] += sign / sizes[r["study"], r["assay"]]
        scores = sorted(changes, reverse=True) + [0.0]
        best = gain = 0.0
        threshold = inf
        for high, low in zip(scores, scores[1:]):
            gain += changes[high]
            if gain > best:
                threshold, best = (high + low) / 2, gain
        return threshold

    shotgun = [r for r in rows if r["rule_verdict"] == DNA]
    host = cutoff(shotgun, "host_rrna_floor", RNA)
    priming = cutoff((r for r in shotgun if not has_leader(r)), "hexamer_gc_delta", RNA)
    unconfirmed = [r for r in rows if r["rule_verdict"] == RNA and check_tagmentation(r, host)]
    tagmentation = cutoff(unconfirmed, "palindrome9", DNA)

    def predict(r):
        verdict = shipped(r)
        if verdict == DNA:
            primed = not has_leader(r) and r["hexamer_gc_delta"] >= priming
            if primed or r["host_rrna_floor"] >= host:
                return RNA
        elif verdict == RNA and check_tagmentation(r, host) and r["palindrome9"] >= tagmentation:
            return DNA
        return verdict

    return predict
