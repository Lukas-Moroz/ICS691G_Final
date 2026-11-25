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
| `docs/` | The shared contract between the two halves, plans, and notes on the data |
| `data/` | Downloads and generated files. **Not in git** (too big); the scripts re-create them |
| `results/` | Summaries and reports produced by the scripts |

The two halves of the code fit together through **[`docs/contract.md`](docs/contract.md)**,
which fixes the file names, file formats and command-line flags.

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

Every pipeline script also has a `--smoke-test` flag. It runs the step on a tiny input in
a minute or two, so you can check that the code works before starting a long run.
