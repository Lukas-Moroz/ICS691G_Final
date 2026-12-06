# Notes on the data

## Reads and ASVs
- 1,128 MiSeq 2 x 300 runs (377 COI, 374 ITS2, 377 16S), downloaded from ENA and
  checked with their MD5 fingerprints.
- The paper's processed ASV tables are not public (its Dryad link is a dead reviewer
  link), so ASVs are re-made from the raw reads with cutadapt + DADA2 (steps 6-7), with
  the paper's filters: samples >= 1,000 reads, ASVs >= 10 reads. Decontam was not run
  because the negative controls were not uploaded.

## The NCBI sample labels are shifted
Each sample record has standard columns (sample name, host, island, date) and extra
columns added by the authors. The extra columns describe a different bird in 374 of 377
records. Matched by their own `sample_id` instead, they agree with the standard columns
for 371 of 372 species, 371 of 372 islands and 370 of 372 dates. So the extra columns
were pasted in a different row order. Only the standard columns are used; guild and
native status come from the paper's Table 1 (`config/study_species.tsv`).

358 samples are used. Left out: 9 recaptures (the earliest sample of each bird is kept)
and 10 birds of species outside the study (8 Kauaʻi ʻElepaio, 2 Puaiohi). The paper's
Table 1 adds up to 356 birds, but its text says 344; some species-by-island counts differ
from Table 1 (e.g. ʻApapane on Kauaʻi: 9 in NCBI vs 20 in Table 1).

## Primers
- COI and ITS2: as printed in the paper.
- 16S: the paper says "EMP 515F/806R", but read 2 of every 16S run starts with the 939R
  primer (`CTTGTGCGGGCCCCCGTCAATTC`), so the amplicon is V4-V5. The SILVA reference is
  cut to V4 (515F-806R), so only read 1 is used, trimmed at the 806R site.
- ITS2: with read pairs, 80% of pairs failed the quality filter (poor read 2 tails) and
  many samples lost all reads at merging (plant ITS2 varies in length, so long inserts
  do not overlap). Only read 1 is used. Local alignment matches a partial-length ASV
  against the full-length references.
- COI uses both reads, merged (the ~180 bp insert overlaps easily).

## Reference libraries
| Marker | Library | References kept |
|---|---|---|
| COI | BOLD, cut to the ANML region (O'Rourke et al. 2020), OSF 2020-08-14 | 739,316 |
| ITS2 | DB4Q2 plant ITS2, full-length set `3_Derep`, figshare v3 | 171,754 |
| 16S | SILVA 138 99%, cut to 515F/806R, QIIME 2 data resources 2024.10 | 313,425 |

The DB4Q2 "restricted" set keeps only 17% of the references (cut with a different
primer), so the full set is used.

## Known gaps
- ENA cannot serve a few read files: their address now leads to a folder (HTTP 301).
  A check of the study's files on 2026-12-06 found 8 such runs across all three markers,
  e.g. SRR29829902 (ITS2, `2280-09047-16S`), which was missing at the checkpoint.
  Step 05 fetches these runs from NCBI with the SRA Toolkit (`fasterq-dump`): the same
  reads and quality scores (checked on SRR29808597 against the ENA copy from 2026-11-25),
  only the read names differ. Its log lists them as "fetched from NCBI instead of ENA".

## Practical limits on the laptop
- ENA sends about 0.2 MB/s per file; step 5 downloads 8 files at once (~1.1 MB/s).
- The disk is nearly full and the project is in `~/Documents`, which iCloud can offload:
  the 1 GB ITS2 reference zip was offloaded (0 bytes on disk) and reading it stalled.
  Keep `data/` outside iCloud-synced folders, or free disk space.

## Comparing with the paper
The paper's ASV table is not public, so ASVs cannot be matched one by one. Step 11
recomputes every number the paper reports instead (`config/published_results.tsv`, taken
from Results 3.1–3.4 of Costantini et al. 2024, doi:10.1002/ece3.70372). Differences to keep in mind:
- The paper named ASVs with a naive Bayes classifier (QIIME 2 `classify-sklearn`); here every
  name comes from the best Smith–Waterman hit and the identity cutoffs in `scripts/classifier.py`.
- The paper's PERMANOVA (adonis2) reports guild, sampling year and location (the methods
  do not say whether in one model) on ASV-level distances (several measures for 16S);
  step 10 tests each grouping on its own, on presence/absence of families.
- 16S here is V4 from read 1 only (see Primers), so fewer ASVs can be told apart to species.
