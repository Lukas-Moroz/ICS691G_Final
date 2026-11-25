# Notes on the data: problems found and decisions made

This file records what was found while getting the data ready, and how each problem
was handled. The numbers come from the scripts' own outputs
(`results/metadata_checks.txt` and `results/reference_summary.txt`) and are recomputed
every time those scripts run.

## 1. Source data

- **Paper:** Costantini et al. (2024), *Ecology and Evolution* 14: e70372,
  doi:10.1002/ece3.70372.
- **Reads:** NCBI BioProject PRJNA1135247, 1,128 Illumina MiSeq runs (2 × 300 bp):
  377 COI, 374 ITS2, 377 16S. Three samples have no ITS2 run.
- **Downloads:** taken from ENA (the European copy of the archive), which gives FASTQ
  files with their original quality scores plus MD5 fingerprints to check them. The
  reads still contain the PCR primers.

## 2. The processed ASVs are not public, so we make our own

The paper's data statement points to a Dryad *reviewer* link that now returns
"404 not found". No public copy was found on Dryad, Zenodo or DataCite (searched on
2026-11-24). So the ASVs are regenerated from the raw reads with the same tools the paper
used (cutadapt + DADA2):

| Step | Paper | This project |
|---|---|---|
| Primer removal | cutadapt (in QIIME 2) | cutadapt 5.2, linked primers (script 06) |
| Quality filter | "Phred > 30" (exact settings not given) | DADA2 `maxEE = 2`, `truncQ = 2`, no fixed length cut (script 07) |
| Denoise / merge / chimeras | DADA2 | DADA2 1.38 (script 07) |
| Contaminant removal | Decontam with negative controls | **not done**: the negative controls were not uploaded (see 3c) |
| Sample filter | < 1,000 reads removed | same |
| ASV filter | < 10 reads in total removed | same (counted after the sample filter) |
| Taxonomy | naive Bayes (classify-sklearn) | **our Smith–Waterman classifier** (the point of the project) |

If the authors send their tables, they can be converted into the same two files
(`asv_sequences.fasta`, `asv_counts.tsv`), and nothing downstream changes.

## 3. The NCBI sample labels are shifted, and how they were repaired

**a. The problem.** Every BioSample record has two groups of columns:

- **Group A**, standard NCBI columns: sample name, host, `geo_loc_name`, `collection_date`.
- **Group B**, the authors' extra columns: `sample_id`, species, island, band number,
  guild, date, and so on.

In all but 3 of the 377 records, group B describes a *different bird* than group A. For
example, record `1490-89708-16S` says host *Chlorodrepanis virens* on Hawaiʻi Island, but
its group B says `sample_id` 2280-37784-16S, Warbling White-eye, Kauaʻi.

**b. The evidence for the repair.** When each group B row is matched by its *own*
`sample_id` instead:

- species agree for 371 of 372 (the 372nd has no group B species)
- island agree for 371 of 372
- collection date agree for 370 of 372 (one has no group B date; one differs: sample
  `BU-XX-OR-OR-16S`, 2017-01-18 vs 1/8/17)

So the extra columns were pasted in a different row order. Group A is trusted; it is
also what the sequencing runs are linked to. Group B is used only as this
double-check. **The guild and native/introduced status come from the paper's Table 1**
(`config/study_species.tsv`), not from NCBI.

**c. Rows that do not match.**

- Five group A sample names have no group B row: three ʻIʻiwi (`1711-72698-032616-16S`,
  `2711-81137-16S`, `1861-01662-16S`) and two Puaiohi. They are kept and flagged as
  "not cross-checked".
- Five group B rows have no group A sample: three ʻAkiapōlāʻau (bands 881-81194,
  sampled twice, and 881-81198) and two negative controls. None of these have
  sequencing runs. In other words, the authors' sample sheet and the uploaded samples
  were not exactly the same list.

**d. Who is in the study.** 358 samples are included. 19 are left out:

- **9 recaptures:** a band number sampled twice. The earliest sample is kept, as the
  paper used one sample per bird.
- **10 birds of species outside the study:** 8 Kauaʻi ʻElepaio and 2 Puaiohi.

**e. Counts vs the paper's Table 1.** Table 1 adds up to 356 birds, but the text says 344.
The NCBI counts differ from Table 1 in places. The largest differences:

- ʻApapane on Kauaʻi: 9 (NCBI) vs 20 (Table 1)
- Warbling White-eye on Kauaʻi: 17 vs 10
- Hawaiʻi ʻAmakihi on Hawaiʻi Island: 29 vs 20

Table 1's round numbers ("20 per island") may be targets rather than final counts.
Both halves of the NCBI metadata agree with each other, so the NCBI labels are used. The
full table is in `results/metadata_checks.txt`.

**f. An independent check for later (optional).** The COI library contains 6,436 bird
sequences, including some honeycreepers (ʻApapane, ʻIʻiwi, *Loxops*, White-eye, House
Finch, …). If the birds' own COI shows up among the COI ASVs, it can confirm a sample's
species label. This is independent of the NCBI text.

**g. Naming quirks.**

- Every sample name ends in `-16S`, even for COI and ITS2 runs; it is just the sample's
  name.
- One bird has a color-band code instead of a band number (`BU-XX-OR-OR-16S`).
- NCBI uses older scientific names for two species:
  - *Loxops mana* = *Manucerthia mana* (ʻAlawī)
  - *Hemignathus kauaiensis* = *Chlorodrepanis stejnegeri* (Kauaʻi ʻAmakihi)

## 4. Primers

COI and ITS2 primers are as printed in the paper. The paper names the 16S primers only as
"EMP 515F/806R". The first reads start with `GTGTCAGC…`, which needs the degenerate 515F
of Parada et al. (2016), so `config/primers.tsv` uses 515F (Parada) and 806R (Apprill).

After primer trimming, the COI smoke-test reads are almost all **181 bp**. That is the
ANML insert length, and also the median length of the BOLD-ANML references, a good sign
that the primers, the trimming and the COI library all match.

## 5. Reference libraries

| Marker | Library | Version | Kept | Named to genus | Named to species |
|---|---|---|---|---|---|
| COI | BOLD records cut to the ANML region (O'Rourke et al. 2020 workflow, cited by the paper) | OSF files of 2020-08-14 | 739,316 | 63% | 50% |
| ITS2 | DB4Q2 plant ITS2, full-length set with duplicates removed (`3_Derep`) | figshare v3, 2022-06-20 (NCBI data of 2021-08-09) | 171,754 | 99.9% | 97% |
| 16S | SILVA 138 (99%) cut to 515F/806R | QIIME 2 data resources 2024.10 | 313,425 | 88% | 19% |

- **Why the full ITS2 set.** DB4Q2 also offers a "restricted" set. It was cut with a
  different reverse primer (ITS4) and keeps only 17% of the references, which could
  drop Hawaiian plants. Local alignment copes with the extra length of full records. If
  speed becomes a problem, the restricted set (29,545 references, median 345 bp) is the
  fallback.
- **Why 16S has few species names.** Most SILVA species labels are "uncultured
  bacterium" or similar, which the cleaning rules blank out. The V4 region rarely
  separates bacterial species anyway.
- **Cleaning rules:** see the top of `scripts/04_prepare_references.py`.

## 6. Practical limits on this computer

- **Download speed.** ENA sends one file at about 0.2 MB/s from here; 8 at once gave
  about 1.1 MB/s in total. Estimated download times with 8 at once: COI 2.5 GB about
  40 minutes, ITS2 4.6 GB and 16S 4.9 GB about 75 minutes each.
- **Disk.** About 14 GB was free after the references were prepared. Scripts 05–07 work
  one marker at a time, and script 07 deletes its temporary files. To free more space:
  - the ITS2 zip (`data/raw/references/ITS2/`, 1 GB) can be deleted after script 04 has run
  - each marker's raw FASTQ folder (`data/raw/fastq/<MARKER>/`) can be deleted after script 07
- **Speed of Smith–Waterman.** Plain Python takes about 3–8 ms per alignment, so about
  an hour per ASV against a full library. The demo needs Codex's compiled copy
  (task X6); the full analysis (Weeks 14–15) is meant for Koa.
