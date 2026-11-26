# What Shapes Ecological Similarity Among Hawaiian Forest Birds?

ICS691G final project. Fecal DNA from 16 Hawaiian forest bird species
(Costantini et al. 2024, NCBI BioProject PRJNA1135247) was sequenced for three markers:
**COI** (arthropod diet), **ITS2** (plant diet) and **16S** (gut bacteria).
Every DNA sequence is named with a **Smith–Waterman aligner written from scratch**
([scripts/smith_waterman.py](scripts/smith_waterman.py)). Then we test whether birds on
the same island are more alike than birds with the same feeding guild or native status.

## Checkpoint review

Start with the [checkpoint draft](results/checkpoint/checkpoint_draft.md). The core
code is [Smith–Waterman](scripts/smith_waterman.py), the [taxonomic assignment rules](scripts/classifier.py),
and the [bird comparison](scripts/10_compare_birds.py). The [data notes](docs/data_notes.md)
explain how the workflow adapts the published methods.

## Setup

```
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

## Run the checkpoint from prepared files

Use the project root. For each marker you want to review, put `asv_sequences.fasta`
and `asv_counts.tsv` in `data/processed/<MARKER>/`, and `reference.fasta` and
`reference_taxonomy.tsv` in `data/reference/<MARKER>/`. Put `birds.tsv` in
`data/processed/`. Supply these files separately when using a fresh clone.

```sh
.venv/bin/python -m unittest discover -s tests -v
.venv/bin/python scripts/09_tune_scoring.py --marker COI
.venv/bin/python scripts/08_classify_asvs.py --marker COI --top 200
.venv/bin/python scripts/10_compare_birds.py
```

Step 09 ranks scoring settings by genus recovery in a held-out reference test.
Step 08 accepts the selected scores through `--match`, `--mismatch` and `--gap`.
Its starting values are `2`, `-3` and `-5`. Step 10 links the classified taxa to
individual birds and writes tables and figures to `results/checkpoint/`.

## Rebuild the inputs from raw reads

Install R and DADA2 for this step.

```
Rscript -e 'install.packages("BiocManager"); BiocManager::install("dada2")'
.venv/bin/python scripts/01_download_metadata.py        # run list + sample records
.venv/bin/python scripts/02_build_bird_table.py         # birds.tsv, runs.tsv
.venv/bin/python scripts/03_download_references.py      # BOLD, DB4Q2, SILVA (1.1 GB)
.venv/bin/python scripts/04_prepare_references.py       # one simple format for all three

# For each marker (COI, ITS2, 16S). Add --subset to step 5 for the 40-bird checkpoint subset.
.venv/bin/python scripts/05_download_reads.py --marker COI --subset
.venv/bin/python scripts/06_trim_primers.py --marker COI
Rscript scripts/07_make_asvs.R COI
```
