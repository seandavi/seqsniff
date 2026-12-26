# E038: scan the rest of the archive's metagenomes with 0.3.2

**Question.** What does seqsniff say about every public SRA run described as metagenomic? E026 and E028 covered 5,599,167.

**Runs** (`prepare.sql`): the other 6,788,962, from 134,482 studies, making 12,388,129 in all.

| Group | Labeled amplicon | Runs |
|---|---|---|
| not vertebrate (soil, water, plants and others) | yes | 5,029,997 |
| not vertebrate | no | 951,974 |
| body site or generic name, no host given | yes | 806,991 |

**How.** E034's scripts, binary and settings on Alpine: 3,395 chunks of 2,000 in random order (salted md5), 320 fetches at once. At E034's pace,
about 29 hours. Results go to `/scratch/alpine/$USER/seqsniff-survey/rest-v0.3.2/`.

**Before using the verdicts.** The benchmark is nearly all human and other vertebrate samples. How well 0.3.2 does on soil, water and plants is unknown
until E039.
