# What Shapes Ecological Similarity Among Hawaiian Forest Birds?

ICS691G final project. It uses fecal DNA from 16 Hawaiian forest bird species
(Costantini et al. 2024, NCBI BioProject PRJNA1135247; three markers: **COI** for
arthropod diet, **ITS2** for plant diet, **16S** for gut bacteria). Every DNA sequence
is identified with a **Smith–Waterman aligner written from scratch**. The question is
whether birds on the same island share more of their diet and microbes than birds that
share a feeding guild or a native/introduced status.

## How the project is organized

| Folder | What is in it |
|---|---|
| `scripts/` | The pipeline, one numbered step per file (`00_…` to `12_…`), plus Codex's Week 12 tools |
| `src/` | The aligner toolbox: Smith–Waterman, taxonomy rules, classifier (built by Codex) |
| `config/` | Small hand-made settings tables: species list, primers, download sources, scoring |
| `tests/` | Unit tests (`unittest`, built into Python) |
| `docs/` | The shared contract, Codex's plan, and notes on the data |
| `data/` | Downloads and generated files. **Not in git** (too big); the scripts re-create them |
| `results/` | Summaries and reports produced by the scripts |

The two halves of the code fit together through **[`docs/contract.md`](docs/contract.md)**,
which fixes the file names, file formats and command-line flags. Problems found in the
data, and how each was handled, are in **[`docs/data_notes.md`](docs/data_notes.md)**.

## The pipeline

| Step | Script | What it does | Status |
|---|---|---|---|
| 0 | `00_check_setup.py` | Checks Python packages, cutadapt, R + DADA2, disk space | done |
| 1 | `01_download_run_tables.py` | Run table (ENA) + sample records (NCBI) | done (full run, seconds) |
| 2 | `02_build_bird_table.py` | Repairs the shifted NCBI labels; builds `birds.tsv`, `runs.tsv` | done (full run, 1 s) |
| 3 | `03_download_references.py` | Downloads SILVA, BOLD-ANML, DB4Q2 (checked by MD5) | done (full run, 2 min) |
| 4 | `04_prepare_references.py` | Converts all three libraries to one format | done (full run, 22 s) |
| 5 | `05_download_reads.py` | FASTQ files for one marker (8 at once) | smoke-tested (2 samples) |
| 6 | `06_trim_primers.py` | Cuts the PCR primers off (cutadapt) | smoke-tested |
| 7 | `07_make_asvs_dada2.R` | Reads → ASVs (DADA2) + the paper's filters | smoke-tested |
| 8 | `08_run_parameter_tuning.py` | Week 12: ranks scoring settings on hidden-answer tests | written; waits for Codex X7 |
| 9 | `09_make_demo_set.py` | Week 13: picks the 6 demo birds and their top ASVs | smoke-tested |
| 10 | `10_classify_demo_asvs.py` | Week 13: Smith–Waterman on the demo ASVs | written; waits for Codex X5/X6 |
| 11 | `11_link_results_to_birds.py` | Week 13: links each identified ASV to its birds | unit-tested; needs step 10 |
| 12 | `12_checkpoint_demo.py` | Week 13: readable report, ʻōhiʻa check, one alignment drawn | unit-tested; needs step 11 |

Every long-running script has a `--smoke-test` flag. It runs the step on a tiny input in
a minute or two and writes to `data/smoke/` and `results/smoke/`, so you can check that
the code works before starting a long run.

## Setup (once per computer)

```
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
Rscript -e 'install.packages("BiocManager"); BiocManager::install("dada2")'
.venv/bin/python scripts/00_check_setup.py
```

## Running the tests

```
.venv/bin/python -m unittest discover -s tests -v
```

## The full run, in order

Steps 1–4 have already been run. Run the rest one marker at a time (COI first, because
it is smallest), and check the disk space in between. The times are rough estimates for
this laptop.

```
# Reads -> ASVs, for each marker (COI, then ITS2, then 16S)
.venv/bin/python scripts/05_download_reads.py --marker COI    # ~40 min (ITS2, 16S: ~75 min each)
.venv/bin/python scripts/06_trim_primers.py --marker COI      # ~10 min
Rscript scripts/07_make_asvs_dada2.R COI                      # ~15-45 min
#   then look at results/COI_read_tracking.tsv and results/COI_primer_trimming.tsv

# Week 12 (needs Codex's X5-X7): rank the scoring settings, then type the
# chosen values into config/scoring.tsv with a one-line reason
.venv/bin/python scripts/08_run_parameter_tuning.py

# Week 13 checkpoint (needs Codex's X5-X6)
.venv/bin/python scripts/09_make_demo_set.py
.venv/bin/python scripts/10_classify_demo_asvs.py    # resumable; can take hours (it stops and restarts safely)
.venv/bin/python scripts/11_link_results_to_birds.py
.venv/bin/python scripts/12_checkpoint_demo.py
```
