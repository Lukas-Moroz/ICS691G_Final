# Mid-term checkpoint (draft)

## Progress reflection

The paper’s Dryad link returned 404, so I used Claude and Codex to help rebuild amplicon sequence variants (ASVs) from the public reads (PRJNA1135247). I checked my Python Smith–Waterman code against Wikipedia’s worked example and kept match +2, mismatch −3, and gap −5 after comparing five scoring settings.

Most of my time went into checking sample labels and preparing the reads. For the 40-bird checkpoint, I linked ASVs to individual birds. One 281-base plant ASV matched ʻōhiʻa references exactly and appeared in birds from Hawaiʻi Island and Maui. Next I’ll run the full cohort and test whether birds from the same island are more similar after accounting for host species.

## Code repository
https://github.com/Lukas-Moroz/ICS691G_Final (share with `lpipes`)

## Preliminary benchmarking

I timed the Smith–Waterman classifier on my laptop (Apple M3 Pro, 11 cores, Low Power
Mode on). Runtime includes loading the reference library. Memory is the most the program
used at any one time.

| Marker | ASVs classified | ASV letters | Reference sequences | Reference letters | Peak memory | Runtime |
|---|---:|---:|---:|---:|---:|---:|
| COI | 200 of 413 | 36,395 | 739,316 | 132,539,972 | 1,259 MB | 31.5 min |
| ITS2 | 100 of 247 | 28,043 | 171,754 | 112,481,976 | 747 MB | 13.2 min |
| 16S | 100 of 2,979 | 25,295 | 313,425 | 86,325,127 | 746 MB | 9.4 min |

**How this compares to the full data.** The test set is 40 of the 358 study birds (11%),
or 1.3 GB of the 12 GB of raw reads. I classified only the most common ASVs. They still
cover most of the reads: 97% for COI, 98% for ITS2 and 75% for 16S.

**What will change in the full run.**
- *Runtime* grows with the number of ASVs, because each ASV is compared with the whole
  reference library. On my laptop, each ASV costs about 9 s (COI), 8 s (ITS2) or 6 s
  (16S). The full data will have many more ASVs, especially for 16S, so I will run it on
  Koa, split into many jobs at once.
- *Memory* depends mostly on the size of the reference library, which stays the same.
  Each job should stay around 0.7–1.3 GB.

[Raw benchmark log](../benchmark.tsv)

## Preliminary results

![How deep the classifier could name each ASV](figure1_classification.png)

**Figure 1. How specifically each ASV was named.** Most ASVs were named to family or
better: 120 of 200 for COI, 99 of 100 for ITS2 and 87 of 100 for 16S. COI has the most
ASVs stopped at order or class. Hawaiian insects are probably poorly covered in BOLD, so
those ASVs did not reach the 90% identity needed for a family name.

![Distances between birds in the same group vs. different groups](figure2_within_vs_between.png)

**Figure 2. Are birds in the same group more alike?** Each box shows the distances between
pairs of birds (0 = the same families, 1 = no families in common). Blue boxes are pairs
in the same group, orange boxes pairs in different groups. For plants (ITS2), birds on
the same island are clearly more alike than birds on different islands (average 0.64 vs.
0.72).

![Variation explained by island, feeding guild, and native status](figure3_factor_effects.png)

**Figure 3. Which grouping explains the most?** A PERMANOVA measures how much of the
difference between birds each grouping explains (R²). The p-value comes from shuffling
the group labels 999 times.

| Marker | Island | Feeding guild | Native status |
|---|---|---|---|
| COI (arthropods), 35 birds | **7.0%** (p = 0.001) | 4.3% (p = 0.043) | 4.2% (p = 0.054) |
| ITS2 (plants), 39 birds | **12.3%** (p = 0.001) | 4.9% (p = 0.077) | 2.1% (p = 0.572) |
| 16S (bacteria), 40 birds | 5.0% (p = 0.012) | **7.0%** (p = 0.001) | 5.8% (p = 0.002) |

**What this means so far.** For diet (arthropods and plants), island explains the most,
as my hypothesis predicts. For gut bacteria, feeding guild explains slightly more than
island. These results are preliminary: the test set has only 2 islands and 4 species,
and "native status" here only separates the white-eyes from the other three species.

[PERMANOVA table](permanova.tsv) · [Taxa found in each bird](bird_taxa.tsv)
