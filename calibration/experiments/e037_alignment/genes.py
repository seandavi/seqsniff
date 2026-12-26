"""genes.tsv: reference id, gene (SSU, LSU, other), length, by looking each SortMeRNA reference up in SILVA's own SSU and LSU files."""
import gzip
import sys
from pathlib import Path

db, silva, out = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
kind = {}
for g in ("SSU", "LSU"):
    for f in silva.glob("SILVA*%sRef*fasta.gz" % g):
        with gzip.open(f, "rt") as h:
            for line in h:
                if line[0] == ">":
                    kind[line[1:].split()[0].split(".")[0], line[1:].split()[0]] = g
ids = {k[1]: v for k, v in kind.items()}
n, name, ln = {}, None, 0
with open(db) as h, open(out, "w") as o:
    def put():
        if name:
            g = ids.get(name, "other")
            n[g] = n.get(g, 0) + 1
            o.write(f"{name}\t{g}\t{ln}\n")
    for line in h:
        if line[0] == ">":
            put()
            name, ln = line[1:].split()[0], 0
        else:
            ln += len(line.strip())
    put()
print(n)
