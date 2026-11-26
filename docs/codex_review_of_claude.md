<!-- This review records the S3 checks of the bird table and reference preparation. -->

# S3 review of the data pipeline

Reviewed `02_build_bird_table.py` and `04_prepare_references.py` at
`86d27de`. Both use the standard library and keep the file formats visible
near the top of the script. The bird table's columns and island spellings
match the contract. The reference writer emits the required eight-column TSV
and verifies that its IDs agree with the FASTA. The two synthetic test
modules passed all 26 tests.

## Findings

1. **Taxonomy levels can shift when an input omits an intermediate rank.**
   The parser strips each rank label and assigns names by field position.
   The synthetic input `d__Bacteria;p__Firmicutes;g__Bacillus;s__Bacillus_subtilis`
   puts `Bacillus` into the class column and `Bacillus subtilis` into order.
   Both pass the output check. Filling slots from the rank labels where
   present, or rejecting out-of-order labels, would keep the genus from
   becoming a higher-rank name. [Reference parser](../scripts/04_prepare_references.py#L135)
2. **Two Group B records with the same sample ID make the cross-check
   depend on record order.** The lookup overwrites the first row with
   the second. If a duplicate contains a different host, island, or date,
   the agreement report compares only the last row. The first two records
   of the fixture can reproduce this by giving them the same Group B
   `sample_id`. The primary Group A fields still determine the bird table.
   Detecting duplicate IDs would make an ambiguous comparison visible.
   [Group B lookup](../scripts/02_build_bird_table.py#L210)
3. **An empty conversion writes empty files before its summary fails.**
   If every input reference is filtered out, the contract check accepts
   the empty FASTA and header-only TSV. The summary then raises
   `ValueError: min() iterable argument is empty`. Check for zero kept
   references before writing and report the filtering counts with the
   marker. [Conversion](../scripts/04_prepare_references.py#L268),
   [summary](../scripts/04_prepare_references.py#L330)

The scripts use explicit loops and name the input sources. The two `main`
functions could use docstrings. The bird metadata report builder also runs
past the plan's guideline of about 40 lines per function.
