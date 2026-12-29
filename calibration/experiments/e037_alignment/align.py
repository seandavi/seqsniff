# Written for Python 3.6, which is what Alpine nodes have.
# ruff: noqa: UP031, UP021, UP022, B905
"""E037: alignment measurements for one run (Python 3.6, standard library; runs on an Alpine node).

  align.py RUN SPOTS PLATFORM HOST KIT WORK      -> one JSON line; the call itself is made in call.py
KIT holds bin/ (minimap2, env/bin/sortmerna), sra/bin, ref/ (smr.fasta, genes.tsv, HOST.mmi). WORK is node-local.
"""
import collections
import json
import os
import re
import subprocess
import sys

run, spots, platform, host, kit, work = sys.argv[1:]
spots = int(spots)
url = "https://sra-pub-run-odp.s3.amazonaws.com/sra/%s/%s" % (run, run)
# ENA's read count is twice the spots for many paired ERR runs, so take the count from the file.
rng = subprocess.run([kit + "/sra/bin/vdb-dump-orig.3.4.1", "--id_range", url], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True).stdout
if "row-count = " in rng:
    spots = int(rng.split("row-count = ")[1].replace(",", ""))
LONG = platform in ("OXFORD_NANOPORE", "PACBIO_SMRT")
want = 10000 if LONG else 100000
start = min(max(3001, spots // 2), max(1, spots - 499))
stop = min(spots, start + want - 1)
threads = os.environ.get("SLURM_CPUS_PER_TASK", "4")
out = dict(run=run, host=host, start=start, stop=stop)
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
NM = re.compile(r"\tNM:i:(\d+)")
os.chdir(work)


def finish(**kw):
    out.update(kw)
    print(json.dumps(out), flush=True)
    sys.exit(0)


# 1. Reads: the first biological read of each spot, as seqsniff takes it.
for src in (url, url, run, run):
    p = subprocess.run([kit + "/sra/bin/" + ("vdb-dump" if src == run else "vdb-dump-orig.3.4.1"), "-R", "%d-%d" % (start, stop),
                        "-C", "READ,READ_START,READ_LEN,READ_TYPE", "-f", "tab", src], stdout=open("rows", "w"), stderr=subprocess.PIPE)
    if p.returncode == 0:
        break
else:
    finish(error=p.stderr.decode()[-300:])
n = bases = 0
with open("reads.fa", "w") as fa:
    for line in open("rows"):
        c = line.rstrip("\n").split("\t")
        if len(c) != 4:
            continue
        for s, ln, kind in zip(c[1].split(","), c[2].split(","), c[3].split(",")):
            if int(ln) > 0 and "BIOLOGICAL" in kind:
                r = c[0][int(s):int(s) + int(ln)].strip("Nn")
                if len(r) >= 50 and r.upper().count("N") < len(r) / 10:
                    fa.write(">%d\n%s\n" % (n, r[:29000]))
                    n += 1
                    bases += len(r)
                break
os.remove("rows")
out.update(reads=n, mean_len=round(bases / n, 1) if n else 0)
if n < 500:
    finish()

# 2. rRNA: best hit per read. BLAST columns: q s id len mm gap qs qe ss se e bits
genes = {}
for line in open(kit + "/ref/genes.tsv"):
    a, g, ln = line.rstrip("\n").split("\t")
    genes[a] = (g, int(ln))
subprocess.run([kit + "/env/bin/sortmerna", "--ref", kit + "/ref/smr.fasta", "--reads", "reads.fa", "--workdir", work + "/smr",
                "--idx-dir", kit + "/ref/smr_idx", "--blast", "1 cigar qcov qstrand", "--num-alignments", "1", "--threads", threads,
                "--aligned", work + "/rrna"], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
hits = {}
for line in open("rrna.blast"):
    c = line.rstrip("\n").split("\t")
    if c[1] == "*" or c[0] in hits:
        continue
    hits[c[0]] = (c[1], int(c[8]), int(c[9]), c[-1])
count, strand, first, bins, full = collections.Counter(), collections.Counter(), collections.Counter(), collections.Counter(), 0
for ref, ss, se, q in hits.values():
    gene, slen = genes.get(ref, ("other", 1))
    count[gene] += 1
    lo, hi = min(ss, se), max(ss, se)
    plus = q == "+"
    strand[plus] += 1
    if gene != "SSU":
        continue
    five = lo if plus else hi
    first[(min(9, int(10.0 * five / slen)), plus)] += 1
    full += hi - lo + 1 >= 0.7 * slen
    a, b = int(100.0 * lo / slen), min(99, int(100.0 * hi / slen))
    for k in range(a, b + 1):
        bins[k] += 1
ssu, rr = count["SSU"], len(hits)
tot, acc, width = sum(bins.values()), 0, 0
for v in sorted(bins.values(), reverse=True):
    if acc >= 0.9 * tot:
        break
    acc += v
    width += 1
out.update(rrna=rr / n, ssu=ssu / n, lsu=count["LSU"] / n, plus=strand[True] / rr if rr else None, rrna_reads=rr,
           start2=sum(v for _, v in first.most_common(2)) / ssu if ssu else None, breadth=width / 100.0 if ssu else None,
           full=full / ssu if ssu else None)

# 3. Host reads and splicing, without the rRNA reads.
def fasta(path):
    name = None
    for line in open(path):
        if line[0] == ">":
            name = line[1:].split()[0]
        else:
            yield name, line.strip()


with open("host.fa", "w") as fa:
    for q, s in fasta("reads.fa"):
        if q not in hits:
            fa.write(">%s\n%s\n" % (q, s))
preset = "splice" if LONG else "splice:sr"
p = subprocess.Popen([kit + "/bin/minimap2", "-ax", preset, "--secondary=no", "-t", threads, kit + "/ref/%s.%s.mmi" % (host, "long" if LONG else "sr"), "host.fa"],
                     stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True)
mapped = spliced = 0
introns = set()
for line in p.stdout:
    if line[0] == "@":
        continue
    c = line.split("\t")
    if int(c[1]) & 0x904 or int(c[4]) < 20:
        continue
    ops = [(int(a), b) for a, b in CIG.findall(c[5])]
    if sum(a for a, b in ops if b in "M=X") < 0.6 * sum(a for a, b in ops if b in "M=XIS"):
        continue
    mapped += 1
    # Repeats give false splices with many mismatches at a few places, so ask for a close match and count distinct introns.
    if "\tts:A:" in line and int(NM.search(line).group(1)) <= (0.1 if LONG else 0.02) * sum(a for a, b in ops if b in "M=XI"):
        pos, found = int(c[3]), False
        for i, (a, b) in enumerate(ops):
            if b == "N" and 70 <= a <= 500000 and sum(x for x, y in ops[:i] if y in "M=X") >= 15 and sum(x for x, y in ops[i:] if y in "M=X") >= 15:
                introns.add((c[2], pos, a))
                found = True
            if b in "MDN=X":
                pos += a
        spliced += found
assert p.wait() == 0
out.update(host_reads=mapped, spliced=spliced, introns=len(introns))

# 4. Pile-up: 1,000 reads against 10,000 others.
every = max(1, n // 11000)
q_n = t_n = 0
with open("q.fa", "w") as q, open("t.fa", "w") as t:
    for i, (name, s) in enumerate(fasta("reads.fa")):
        if i % every:
            continue
        if (i // every) % 11 == 0 and q_n < 1000:
            q.write(">%s\n%s\n" % (name, s))
            q_n += 1
        elif t_n < 10000:
            t.write(">%s\n%s\n" % (name, s))
            t_n += 1
p = subprocess.Popen([kit + "/bin/minimap2", "-c", "-k", "15", "-w", "5", "-m", "25", "-s", "40", "-f", "1000000,1000000", "-P", "-t", threads, "t.fa", "q.fa"],
                     stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True)
seen = collections.defaultdict(set)
for line in p.stdout:
    c = line.split("\t", 9)
    if int(c[3]) - int(c[2]) >= 0.5 * min(int(c[1]), int(c[6])):
        seen[c[0]].add(c[5])
assert p.wait() == 0
out.update(pile=sum(len(v) >= 0.1 * t_n for v in seen.values()) / q_n, pile_q=q_n, pile_t=t_n)
finish()
