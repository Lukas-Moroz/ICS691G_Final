# Plan B — Codex

> **Read `docs/contract.md` first.** It is the shared contract. Section 5 pins the
> *exact* command-line flags for `classify_asvs.py` (X5) and the Week 12 tools (X7),
> and Claude's scripts call them with exactly those flags.

**Context.** This is a class project about fecal DNA from Hawaiian forest birds. Each DNA
sequence (an "ASV") is identified by aligning it against a library of known sequences using
**Smith–Waterman local alignment, written from scratch**. You build that toolbox: the aligner,
taxonomy rules, the classifier, a fast version, and parameter-testing tools. Another agent
(Claude) builds the data side at the same time. You never need the internet or real data;
you make tiny fake test files. The code must be simple enough to teach a high-school student
and easy for a person to review.

**Where to work.**
- Work in the folder `ICS691G_Final_codex`, next to `ICS691G_Final`. It is a git worktree
  on branch `codex/aligner`.
- Use the Python at `../ICS691G_Final/.venv/bin/python`, which has numpy and numba.
- Run tests from the folder root: `../ICS691G_Final/.venv/bin/python -m unittest discover -s tests -v`

## Rules

1. **Write it out.**
   - Use plain `for` loops and `if` statements. No nested list comprehensions, lambdas,
     `map`/`filter`, recursion or regex.
   - Use descriptive names: `score_matrix`, not `H`.
   - Every file starts with a plain-English comment block: what the file does and where it
     fits in the project.
   - Every function has a docstring: what goes in, what comes out, and why.
   - Comments explain *why*. Keep functions under about 40 lines.
2. **No shortcuts.**
   - Never import an aligner or bioinformatics library (Biopython, parasail, scikit-bio,
     edlib, BLAST, vsearch, …).
   - Use only the standard library, except numpy and numba in `smith_waterman_fast.py`.
   - Never hard-code answers.
3. **Tests.**
   - Use `unittest` only.
   - Every expected value comes from hand arithmetic shown in a comment, for example
     `# 5 matches × 3 − 1 gap × 2 = 13`.
   - Never paste the program's own output as the expected answer.
4. **One task = one commit.**
   - Message format: `X2: short title`. The body has three parts: what changed, how to
     review it, and the smoke test command → result.
   - `git add` only your own files, by name.
   - Never `git add -A`, `git add .`, stash, reset, rebase or push.
5. **Stay in your lane.**
   - Only touch the files listed in `docs/contract.md`, section 7.
   - Write anything you need from Claude in `docs/codex_requests.md`.
6. **If something is unclear or looks wrong, stop and ask.** Don't guess.

## Tasks

### X1 · FASTA helpers (`src/fasta_tools.py` + tests)
- `read_fasta(path)` returns a list of `(id, sequence)` in file order. It raises
  `ValueError`, with the line number, if:
  - sequence text appears before any header
  - an ID repeats
  - a record is empty
- `write_fasta(records, path, line_width=80)`
- `clean_sequence(seq)` strips whitespace, uppercases, and changes U to T.
- `reverse_complement(seq)` swaps A↔T, C↔G, R↔Y, K↔M, B↔V and D↔H. N, S and W stay the
  same. Any other letter raises `ValueError`.
- **Tests:**
  - wrapped records, blank lines, a header with extra words, and a write→read round trip
  - `reverse_complement("AACG") == "CGTT"`. By hand: reverse to get GCAA, then complement
    to get CGTT.
  - reverse-complementing twice gives back the original

### X2 · Smith–Waterman in pure Python (`src/smith_waterman.py`)
- `check_scoring(match, mismatch, gap)` raises `ValueError` unless match > 0,
  mismatch < 0 and gap < 0.
- `substitution_score(a, b, match, mismatch)` counts a match only if the two letters are
  equal **and** are A, C, G or T. N against N is a mismatch.
- `build_score_matrix(seq1, seq2, match, mismatch, gap)` returns
  `(score_matrix, best_score, best_row, best_col)`.
  - Row 0 and column 0 are all zeros.
  - Each cell = max(0, diagonal + substitution score, up + gap, left + gap).
  - The best cell is the **first** highest cell, scanning rows top to bottom and each row
    left to right. Use `>`, not `>=`.
- `trace_back(...)` returns `(aligned1, aligned2, start1, start2)`.
  - Walk back from the best cell until you reach a 0.
  - At each step, prefer diagonal, then up (seq1 letter against `-`), then left
    (`-` against seq2 letter).
- `align(seq1, seq2, match=2, mismatch=-3, gap=-5)` returns an `Alignment` dataclass with:
  - `score`, `aligned_seq1`, `aligned_seq2`
  - `start1`, `end1`, `start2`, `end2`
  - `matches`, `mismatches`, `gaps`, and `alignment_length` (number of columns, gaps included)
  - `percent_identity` = 100 × matches / alignment_length, or 0.0 if the alignment is empty
  - a `.pretty()` method that returns 3 lines: seq1, a `|` under each match, seq2
- If the score is 0, the alignment is empty and all starts and ends are 0.
- `best_score_only(...)` keeps only two rows in memory. It is the fast way to scan a big library.
- `format_matrix(seq1, seq2, score_matrix)` prints a small matrix, for teaching.

### X3 · Tests for X2 (`tests/test_smith_waterman.py`)
Every row of this table was checked with a separate implementation:

| # | seq1 | seq2 | match/mismatch/gap | score | aligned seq1 / seq2 | seq1 slice | seq2 slice | % identity |
|---|---|---|---|---|---|---|---|---|
| 1 | TGTTACGG | GGTTGACTA | 3/−3/−2 | 13 (5×3 − 2) | `GTT-AC` / `GTTGAC` | [1:6] | [1:7] | 83.33 |
| 2 | ACGTACGT | ACGTACGT | 2/−3/−5 | 16 | identical | [0:8] | [0:8] | 100 |
| 3 | AAAA | TTTT | 2/−3/−5 | 0 | empty | [0:0] | [0:0] | 0 |
| 4 | ACGT | TTTACGTTT | 2/−3/−5 | 8 | `ACGT` / `ACGT` | [0:4] | [3:7] | 100 |
| 5 | ACGTACGT | ACGTTCGT | 2/−3/−5 | 11 (7×2 − 3) | both full length | [0:8] | [0:8] | 87.5 |
| 6 | ACGTACGTAC | ACGTCGTAC | 2/−3/−5 | 13 (9×2 − 5) | `ACGTACGTAC` / `ACGT-CGTAC` | [0:10] | [0:9] | 90 |
| 7 | same as 6 | same as 6 | 2/−3/−2 | 16 (9×2 − 2) | same as 6 | [0:10] | [0:9] | 90 |

- In case 1, the best cell is row 6, column 7, counting the zero row and column.
- **Property tests** on 300 random pairs (fixed seed, lengths 0–40, letters ACGTN):
  - `best_score_only` equals `align().score`
  - the score is never negative, and score(a, b) equals score(b, a)
  - the two aligned strings have the same length
  - removing the dashes gives back the slices
  - adding up the score column by column from the aligned strings gives the reported score
- Bad scoring parameters raise `ValueError`.

### X4 · Taxonomy rules (`src/taxonomy_tools.py` + tests)
- `RANKS` (the seven ranks) and `DEFAULT_IDENTITY_CUTOFFS` (as in the contract).
- `read_taxonomy_table(path)` returns `{ref_id: [7 names]}`.
- `common_ancestor(list_of_taxonomies)` keeps names from the top down while **all** of them
  agree and are not empty. At the first disagreement, that rank and everything below it
  become empty.
- `trim_by_identity(taxonomy, identity, cutoffs)` blanks every rank whose cutoff is higher
  than the identity, plus every rank below it.
- `lowest_named_rank(taxonomy)` returns, for example, `"family"`, or `"unassigned"`.
- **Tests, worked by hand:**
  - same genus, different species → species is blank
  - different orders → order and everything below is blank
  - 91% identity → family is kept, genus and species are blank
  - an empty list raises `ValueError`

### X5 · Classifier (`src/classify_asvs.py` + tests + hand-made fixtures)
Each step below is its own small function:
1. Score the ASV against every reference with `best_score_only`. With `--both-strands`,
   also score its reverse complement.
2. Keep the best score and **every** reference tied with it.
3. Fully `align` the ASV against the first tied reference to get identity,
   coverage = 100 × (end1 − start1) / len(ASV), and strand.
4. Taxonomy = `common_ancestor` of all the tied references.
5. If coverage is below the minimum, the ASV is unassigned. Otherwise apply `trim_by_identity`.
6. Return one row with the contract columns.

Command line (exact flags in `docs/contract.md`, section 5):
```
python src/classify_asvs.py --asvs A.fasta --reference-fasta R.fasta --reference-taxonomy R.tsv --output OUT.tsv
       [--match --mismatch --gap --both-strands --fast --limit N --min-coverage 80]
```
- Stop with an error if any reference has no taxonomy row, and show the first 5.
- Write the header once, then write and flush one row per ASV.
- **Resumable:** skip ASV IDs that are already in OUT.tsv.
- Print one progress line per ASV, with the seconds it took.
- **Fixtures:** 6–8 made-up references (30–60 bp) and 4 ASVs, with expected results worked
  out by hand in comments:
  - an exact copy of one reference
  - a copy with 1 mismatch
  - an ASV that ties two references of different species → species blank
  - a random sequence → unassigned
- **Tests:**
  - the 4 cases above
  - resuming: run with `--limit 2`, then a full run, and check there are no duplicate rows
  - a missing taxonomy row causes an error
  - the output header exactly matches the contract

### X6 · Fast copy of the aligner (`src/smith_waterman_fast.py`, `tests/test_fast_matches_slow.py`, `scripts/benchmark_speed.py`)
- `encode_sequence(seq)` returns a numpy int8 array: A=0, C=1, G=2, T=3, anything else 4.
  Code 4 never matches anything, not even another 4, which keeps X2's rule.
- `best_score_only_fast(...)` uses **the same loops** as `best_score_only`, with
  `@numba.njit` added. Its comment says: "same recipe, only the engine changes."
- With `--fast`, the classifier encodes all references once when it loads them.
- **Tests:** 1,000 random pairs (fixed seed, lengths 0–300, letters ACGTN) give exactly the
  same scores as the pure-Python version, and the 7 table cases still pass.
- **Benchmark:**
  1. Call the function once first to warm it up. Add a comment explaining that numba
     compiles on the first call.
  2. Time pure vs fast on a 157×181 pair (COI-sized) and a 253×253 pair (16S-sized).
  3. Print ms per alignment, and the hours one ASV would take against 739,345 and
     313,734 references.
- **Smoke test:** `benchmark_speed.py --quick`

### X7 · Week 12 tools (`scripts/make_mock_queries.py`, `scripts/evaluate_parameters.py`, `tests/test_mock_tools.py`)
Exact flags and output columns are in `docs/contract.md`, section 5.
- **`make_mock_queries.py`** (`--genera 200 --queries 50 --substitution-rate 0.01 --seed 1`):
  1. Find genera with at least 3 references named to species.
  2. Pick genera at random. The mini library is all of their references.
  3. Pick the references that the test queries will be copied from.
  4. Copy each one and change about 1% of its letters to a different base.
  5. **Remove each original from the mini library**, so the exact answer is hidden but its
     relatives stay.
  6. Write `mini_library.fasta`, `mini_library.tsv`, `queries.fasta` and `truth.tsv`.
- **`evaluate_parameters.py`:**
  - At the top of the file, a plain list of settings (match, mismatch, gap):
    - (1, −1, −2): textbook
    - (2, −3, −5): BLAST-like
    - (1, −3, −5): strict
    - (2, −1, −2): lenient
    - (5, −4, −8): EDNAFULL-like
  - For each setting, classify every query with X5's `classify_one` (the fast version if
    available). Count correct, wrong and unassigned calls at each rank.
  - Write `results/week12/<MARKER>_parameter_comparison.tsv`, plus a per-query detail file
    (best identity, and whether the genus was right). Print a summary table.
- **Smoke test:** 5 genera × 5 queries × 2 settings on fake data.

### X8 · Teaching piece (`scripts/show_small_alignment.py` + `docs/how_smith_waterman_works.md`)
- The script prints the full matrix for test case 1, marks the best cell, and shows the
  traceback path and the `.pretty()` output.
- The doc is at most 2 pages, for a high-school reader, and uses the script's real printout.
  It covers:
  - what an alignment is, and why it's *local*
  - 2–3 matrix cells worked out by hand
  - how the traceback works
  - how a score becomes a name: best match → ties → common ancestor → identity cutoffs
  - why a fast copy exists

### X9 · Cross-review (at sync point S3)
- Read, but never edit, `../ICS691G_Final/scripts/02_build_bird_table.py` and
  `../ICS691G_Final/scripts/04_prepare_references.py`.
- Check them against the same rules and write your findings in `docs/codex_review_of_claude.md`.
