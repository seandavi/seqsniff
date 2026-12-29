"""E037: turn align.py's measurements into a call, by the README's table.   call.py ALIGN.jsonl > calls.tsv"""
import json
import sys


def call(m: dict) -> tuple[str, str]:
    if m.get("error"):
        return "error", m["error"][-80:]
    if m.get("reads", 0) < 500:
        return "undetermined", "1 few reads"
    ssu, rr, host, spl = m["ssu"], m["rrna"], m["host_reads"], m["spliced"]
    focused = ssu > 0 and (m["start2"] >= 0.6 or m["breadth"] <= 0.5 or m["full"] >= 0.5)
    if spl >= 0.02 * host and m["introns"] >= 20:
        return "metatranscriptome", "2 splicing"
    if ssu >= 0.5 and focused:
        return "amplicon", "3 focused SSU"
    if m["pile"] >= 0.5 and ssu < 0.5:
        return "amplicon", "4 pile-up"
    if 0.05 <= ssu < 0.5 and focused:
        return "mixed", "5 focused SSU, minority"
    if rr >= 0.2 and not focused:
        return "metatranscriptome", "6 rRNA"
    if m["rrna_reads"] >= 100 and max(m["plus"], 1 - m["plus"]) >= 0.95:
        return "metatranscriptome", "7 strand"
    if rr < 0.01 and m["pile"] < 0.1:
        return "shotgun", "8 little rRNA, no pile-up"
    return "undetermined", "9 none"


if __name__ == "__main__":
    cols = ["run", "call", "rule", "host", "reads", "mean_len", "rrna", "ssu", "lsu", "plus", "rrna_reads", "start2", "breadth", "full",
            "host_reads", "spliced", "introns", "pile"]
    print(*cols, sep="\t")
    for line in sorted(open(sys.argv[1])):
        m = json.loads(line)
        m["call"], m["rule"] = call(m)
        print(*[("" if (v := m.get(c)) is None else round(v, 4) if isinstance(v, float) else v) for c in cols], sep="\t")
