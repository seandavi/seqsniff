# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy"]
# ///
"""Build reference/rfam15.0_euk_srna_k21_s16.u64: the eukaryotic and archaeal counterpart of
the shipped bacterial small-RNA sketch (rfam15.2_srna_k21_s16.u64), same k, scale and hash.

Input: Rfam 15.0 seed alignments, https://ftp.ebi.ac.uk/pub/databases/Rfam/15.0/Rfam.seed.gz
(public, CC0). Nothing comes from the dev reads.

    uv run build_euk_srna.py Rfam.seed.gz reference/rfam15.0_euk_srna_k21_s16.u64

Seed sequences, not the "full" hits: the full Metazoa_SRP family is mostly Alu-like genomic
copies, and a sketch built from it fires on a fifth of the reads of human DNA.

Families: SRP RNA (7SL) of metazoa, plants, fungi, protozoa and archaea; 7SK; RNase MRP;
nuclear and archaeal RNase P; U1, U2 and U3. All are abundant, stable, non-polyadenylated
transcripts of single- or low-copy genes, so they are common in RNA libraries and rare in DNA.
Metazoan SRP RNA keeps only its S domain: the Alu domain (first 100 and last 50 nt) is the
ancestor of Alu and B1 repeats, which fill mammalian DNA.
K-mers that include a homopolymer run of 8 or more are left out.
"""
import gzip, sys
import numpy as np

K, SCALE = 21, 16
FAMILIES = ["RF00017", "RF01855", "RF01502", "RF01856", "RF01857", "RF00100", "RF00030",
            "RF00009", "RF00373", "RF00003", "RF00004", "RF00012"]
ALU_DOMAIN = {"RF00017": (100, 50)}  # bases dropped from the 5' and 3' end
CODE = np.full(256, 4, dtype=np.uint8)
for i, b in enumerate(b"ACGT"):
    CODE[b] = i
CODE[ord("U")] = 3


def seeds(path) -> dict[str, set[bytes]]:
    """Ungapped seed sequences of each wanted family, from the Stockholm file."""
    out: dict[str, set[bytes]] = {}
    acc, rows = "", {}
    with gzip.open(path, "rb") as fh:
        for line in fh:
            if line.startswith(b"#=GF AC"):
                acc = line.split()[2].decode()
            elif line.startswith(b"//"):
                if acc in FAMILIES:
                    out[acc] = {b"".join(v).upper().replace(b"U", b"T") for v in rows.values()}
                acc, rows = "", {}
            elif acc in FAMILIES and line.strip() and not line.startswith(b"#"):
                name, aln = line.split()[:2]
                rows.setdefault(name, []).append(aln.replace(b".", b"").replace(b"-", b""))
    return out


def splitmix64(x):
    x = x.astype(np.uint64, copy=True)
    with np.errstate(over="ignore"):
        x ^= x >> np.uint64(30); x *= np.uint64(0xBF58476D1CE4E5B9)
        x ^= x >> np.uint64(27); x *= np.uint64(0x94D049BB133111EB)
        x ^= x >> np.uint64(31)
    return x


def sketch(seq: bytes) -> np.ndarray:
    """Hashes below 2^64/SCALE of the canonical 21-mers without N or an 8+ homopolymer."""
    c = CODE[np.frombuffer(seq, dtype=np.uint8)]
    if len(c) < K:
        return np.empty(0, dtype=np.uint64)
    run = np.ones(len(c), dtype=np.int64)
    for i in range(1, len(c)):
        if c[i] == c[i - 1]:
            run[i] = run[i - 1] + 1
    bad = (c == 4) | (run >= 8)
    cc = np.where(c == 4, 0, c).astype(np.uint64)
    n = len(c) - K + 1
    fwd = np.zeros(n, dtype=np.uint64); rc = np.zeros(n, dtype=np.uint64)
    for j in range(K):
        fwd = (fwd << np.uint64(2)) | cc[j : j + n]
        rc |= (np.uint64(3) - cc[j : j + n]) << np.uint64(2 * j)
    nb = np.concatenate([[0], np.cumsum(bad)])
    h = splitmix64(np.minimum(fwd, rc)[(nb[K:] - nb[:n]) == 0])
    return np.unique(h[h < np.uint64((1 << 64) // SCALE)])


def main(seed_file: str, out: str) -> None:
    keep = []
    fams = seeds(seed_file)
    for fam in FAMILIES:
        lo, hi = ALU_DOMAIN.get(fam, (0, 0))
        chunks = [sketch(s[lo : len(s) - hi]) for s in fams[fam] if len(s) - lo - hi >= 60]
        keep.append(np.unique(np.concatenate(chunks)))
        print(fam, len(chunks), "sequences", len(keep[-1]), "hashes")
    arr = np.unique(np.concatenate(keep)).astype("<u8")
    arr.tofile(out)
    print(len(arr), "hashes", arr.nbytes, "bytes")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
