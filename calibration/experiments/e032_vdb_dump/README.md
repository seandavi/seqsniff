# E032: `fastq-dump` was downloading every read name in the run

**What we saw.** Two survey batches (E026) took 105 and 83 minutes; most take 10. They are 54-76%
PRJEB80544, DNBSEQ runs of 60-280 million spots. Load on the server wasn't it: in that hour the CPU was 84%
idle and the disk quick (8 ms waits), but the network carried 709 MB/s, almost twice the 400 MB/s of the
hour before.

**Why.** `fastq-dump` opens the read names whatever it is told to print. In runs loaded by NCBI's newer
FASTQ loader (sharq), one name needs an index of all of them. For 3,000 reads of
ERR13721236 (72M reads):

| Columns read | Time | Downloaded |
|---|---|---|
| `fastq-dump`, with or without names in its output | 16 s | 540 MB |
| `vdb-dump`, NAME only | 24 s | 540 MB |
| `vdb-dump`, READ and QUALITY | 3.4 s | 0.7 MB |

Older-style runs weren't affected (about 1 MB). The same downloads were the hidden `.sra.cache` files that
saturated `/data` on 2026-12-23.

**Fix (0.3.1).** `--source sra` reads bases, qualities and read layout with `vdb-dump`, and gets the head and
the second slice in one call. Local `.sra` files and SOLiD runs still use `fastq-dump`: SOLiD is
stored in color space, which `vdb-dump` converts to bases.

**Check.**

- Same reads as the benchmark's cache on 156 of 156 non-SOLiD runs, across 8 platforms.
- Three whole survey batches, 5,999 runs and 12,011 samples: every feature identical to `fastq-dump`'s.
- Time per 2,000 runs at 32 fetches: 6,320 to 270 s for the worst batch, about 600 to 270-300 s for ordinary ones.

E011's limit of 64 concurrent fetches was measured with `fastq-dump` and could be measured again.
