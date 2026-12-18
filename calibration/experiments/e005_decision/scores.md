## train: 457 runs, 455 correct

| truth \ verdict | shotgun | amplicon | mixed | metatranscriptome | low-info |
|---|---|---|---|---|---|
| shotgun | 203 | 0 | 0 | 0 | 0 |
| amplicon | 0 | 185 | 1 | 0 | 0 |
| mixed | 0 | 1 | 5 | 0 | 0 |
| metatranscriptome | 0 | 0 | 0 | 24 | 0 |
| low-info | 0 | 0 | 0 | 0 | 38 |

| class | runs | precision | recall |
|---|---|---|---|
| shotgun | 203 | 1.000 | 1.000 |
| amplicon | 186 | 0.995 | 0.995 |
| mixed | 6 | 0.833 | 0.833 |
| metatranscriptome | 24 | 1.000 | 1.000 |
| low-info | 38 | 1.000 | 1.000 |

Label check: 6/6 known mislabels flagged; 1/398 correct labels flagged.

## heldout: 171 runs, 166 correct

| truth \ verdict | shotgun | amplicon | metatranscriptome | low-info |
|---|---|---|---|---|
| shotgun | 51 | 0 | 0 | 0 |
| amplicon | 0 | 90 | 0 | 0 |
| metatranscriptome | 5 | 0 | 10 | 0 |
| low-info | 0 | 0 | 0 | 15 |

| class | runs | precision | recall |
|---|---|---|---|
| shotgun | 51 | 0.911 | 1.000 |
| amplicon | 90 | 1.000 | 1.000 |
| metatranscriptome | 15 | 1.000 | 0.667 |
| low-info | 15 | 1.000 | 1.000 |

Label check: 15/15 known mislabels flagged; 5/128 correct labels flagged.

