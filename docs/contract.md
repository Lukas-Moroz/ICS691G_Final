# Shared contract (Claude ↔ Codex)

This project is built by two agents working at the same time:

- **Claude** builds the *data side*: downloads, sample metadata, reference libraries,
  ASVs (the DNA sequences found in each bird's sample), and the checkpoint demo.
- **Codex** builds the *aligner side*: Smith–Waterman, taxonomy rules, the classifier,
  the fast version, and the Week 12 parameter-testing tools.

This file says exactly how the two halves fit together: file names, file formats, and
command-line flags. **If the code and this file disagree, this file wins.** To change
something here, write the request down; don't quietly change the format.

---

## 1. Names

- Markers are spelled exactly: `COI`, `ITS2`, `16S`.
- Islands are spelled exactly: `Kauai`, `Oahu`, `Maui`, `Hawaii`. Data files use plain
  letters only; printed reports may use the ʻokina.

## 2. File formats

All tables are **tab-separated** text files with **one header row**.

### FASTA (`*.fasta`)
- A header line starts with `>`. The ID is the text after `>` up to the first space;
  anything after the first space is ignored.
- The sequence follows on one or more lines.
- IDs are unique within a file.
- ASV files contain only `A C G T`. Reference files may also contain other IUPAC
  letters (for example `N`, `R`, `Y`). The aligner treats those as mismatches.

### `reference_taxonomy.tsv`
```
ref_id	kingdom	phylum	class	order	family	genus	species
```
- An unknown name is an **empty string**. There are no prefixes like `k__` or `d__`.
- For 16S, the `kingdom` column holds the domain (for example `Bacteria`).

### `asv_counts.tsv`
```
sample_name	asv_id	reads
```
- One row for each (sample, ASV) pair with `reads > 0`.

### `birds.tsv` (Claude's side; listed here so everyone knows it)
```
sample_name	biosample_accession	band_number	collection_date	species_scientific	species_common	species_code	island	foraging_guild	native_status	include_in_study	note
```
- `native_status` is `native` or `introduced`. `include_in_study` is `yes` or `no`.
- `species_common` may contain Hawaiian spelling (ʻokina, kahakō); files are UTF-8.

### `classifications.tsv` (the classifier's output), columns in this exact order
```
asv_id	best_ref_id	n_tied_refs	strand	score	percent_identity	query_coverage	alignment_length	kingdom	phylum	class	order	family	genus	species	lowest_rank	match	mismatch	gap
```
- `strand` is `+` (the ASV as given) or `-` (its reverse complement).
- `lowest_rank` is one of the seven rank names, or `unassigned`.

## 3. Scoring defaults (linear gaps)

| setting | default |
|---|---|
| match | +2 |
| mismatch | −3 |
| gap (each gap letter) | −5 |
| minimum query coverage | 80 % |
| identity cutoffs | species 98 · genus 95 · family 90 · order 85 · class 80 · phylum 75 |

These are **starting values**. Week 12 tunes match/mismatch/gap. The chosen values are
stored per marker in `config/scoring.tsv`.

## 4. Coordinates

Positions use Python slice style: `seq1[start1:end1]` is exactly the aligned part of
`seq1`, with the dashes removed.

## 5. Command lines (exact flags)

### `src/classify_asvs.py` (Codex, task X5)
```
python src/classify_asvs.py
    --asvs A.fasta
    --reference-fasta R.fasta
    --reference-taxonomy R.tsv
    --output OUT.tsv
    [--match 2] [--mismatch -3] [--gap -5] [--min-coverage 80]
    [--both-strands] [--fast] [--limit N]
```
- Writes `classifications.tsv` format (section 2). It is resumable: ASV IDs that are
  already in `OUT.tsv` are skipped.

### `scripts/make_mock_queries.py` (Codex, task X7)
```
python scripts/make_mock_queries.py
    --reference-fasta R.fasta
    --reference-taxonomy R.tsv
    --output-folder FOLDER
    [--genera 200] [--queries 50] [--substitution-rate 0.01] [--seed 1]
```
Writes these files into `FOLDER`:
- `mini_library.fasta`
- `mini_library.tsv` (in `reference_taxonomy.tsv` format)
- `queries.fasta`
- `truth.tsv`, with header `query_id kingdom phylum class order family genus species`

### `scripts/evaluate_parameters.py` (Codex, task X7)
```
python scripts/evaluate_parameters.py
    --library-fasta FOLDER/mini_library.fasta
    --library-taxonomy FOLDER/mini_library.tsv
    --queries FOLDER/queries.fasta
    --truth FOLDER/truth.tsv
    --marker COI
    --output-folder results/week12
    [--fast] [--max-settings N]
```
`--max-settings N` uses only the first N scoring settings in the list (for smoke tests).

It writes two files:
- `results/week12/<MARKER>_parameter_comparison.tsv`, one row per (setting, rank):
  ```
  match	mismatch	gap	rank	queries	correct	wrong	unassigned	percent_correct
  ```
- `results/week12/<MARKER>_query_details.tsv`, one row per (setting, query):
  ```
  match	mismatch	gap	query_id	best_ref_id	percent_identity	true_genus	predicted_genus	genus_result
  ```
  `genus_result` is `correct`, `wrong` or `unassigned`.

## 6. Where files live

```
config/                      small hand-made settings tables (committed)
data/raw/                    downloads exactly as received (not committed)
data/processed/birds.tsv     one row per bird sample (not committed)
data/processed/runs.tsv      one row per sequencing run
data/processed/<MARKER>/asv_sequences.fasta, asv_counts.tsv
data/reference/<MARKER>/reference.fasta, reference_taxonomy.tsv
data/reference/<MARKER>/smoke_reference.fasta, smoke_reference_taxonomy.tsv  (2,000 random refs)
data/demo/                   the checkpoint demo's chosen birds and ASVs
data/smoke/                  everything made by --smoke-test runs
results/                     summaries and reports
```

## 7. Who owns which files

Codex creates and edits **only** these files:

- `src/fasta_tools.py`, `src/smith_waterman.py`, `src/smith_waterman_fast.py`,
  `src/taxonomy_tools.py`, `src/classify_asvs.py`
- `tests/test_fasta_tools.py`, `tests/test_smith_waterman.py`, `tests/test_taxonomy_tools.py`,
  `tests/test_classify_asvs.py`, `tests/test_fast_matches_slow.py`, `tests/test_mock_tools.py`,
  and everything in `tests/fixtures_aligner/`
- `scripts/benchmark_speed.py`, `scripts/make_mock_queries.py`,
  `scripts/evaluate_parameters.py`, `scripts/show_small_alignment.py`
- `docs/how_smith_waterman_works.md`, `docs/codex_requests.md`,
  `docs/codex_review_of_claude.md`

**Everything else belongs to Claude**: `README.md`, `requirements.txt`, `.gitignore`,
`config/`, this file, `docs/data_notes.md`, `docs/review_notes.md`, the numbered scripts
`scripts/00_…` to `scripts/12_…`, `scripts/download_tools.py`, `scripts/table_tools.py`,
`tests/script_loader.py`, `tests/test_bird_table.py`, `tests/test_prepare_references.py`,
`tests/test_demo_steps.py`, and `tests/fixtures_data/`.

## 8. Import convention

Every test and script that uses our own code starts with these lines (comment included):
```python
# Let Python find our own code in the src/ folder.
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
```

## 9. How to run the tests

From the project folder:
```
.venv/bin/python -m unittest discover -s tests -v
```
