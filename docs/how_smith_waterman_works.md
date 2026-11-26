<!-- This guide teaches the local alignment and naming rules used by the project. -->

# How Smith–Waterman works

An **alignment** lines up DNA letters so you can compare them. Each matching pair
earns points, each mismatch costs points, and each dash costs points. A dash
represents a gap in one sequence. A **local** alignment can start and end
anywhere, so a good match in the middle can win even when the ends differ.

## Fill the grid

Put one sequence along the rows and the other along the columns. Start the top
row and left column at zero. For each other cell, look at its three neighbors.
Coming from the diagonal compares two letters. Coming from above or the left
lines up a letter with a gap. Keep the largest of the three new scores and zero.
Zero lets an alignment start fresh.

Run `python scripts/show_small_alignment.py` from the project folder to see this
example. The dash in each heading marks the zero row or column.

```text
Rows: TGTTACGG   Columns: GGTTGACTA
Match: +3   Mismatch: -3   Gap: -2
     -  G  G  T  T  G  A  C  T  A
  -  0  0  0  0  0  0  0  0  0  0
  T  0  0  0  3  3  1  0  0  3  1
  G  0  3  3  1  1  6  4  2  1  0
  T  0  1  1  6  4  4  3  1  5  3
  T  0  0  0  4  9  7  5  3  4  2
  A  0  0  0  2  7  6 10  8  6  7
  C  0  0  0  0  5  4  8 13*11  9
  G  0  3  3  1  3  8  6 11 10  8
  G  0  3  6  4  2  6  5  9  8  7
* Best score: 13 at row 6, column 7
Traceback: (6, 7)=13 -> (5, 6)=10 -> (4, 5)=7 -> (4, 4)=9 -> (3, 3)=6 -> (2, 2)=3 -> (1, 1)=0
GTT-AC
||| ||
GTTGAC
```

- At **(2, 2)**, G meets G. The diagonal starts at 0, so it earns 0 + 3 = 3.
  Either gap would cost 2 from a starting score of 0.
- At **(4, 5)**, T meets G. The diagonal gives 4 − 3 = 1, above gives
  4 − 2 = 2, and left gives 9 − 2 = 7. The gap from the left wins.
- At **(6, 7)**, C meets C. The diagonal gives 10 + 3 = 13, above gives
  8 − 2 = 6, and left gives 8 − 2 = 6. The match wins.

## Follow the winning path back

Start at the starred cell and follow the moves that earned its score until
you reach zero. When moves tie, try diagonal first, then up, then left. Read
the aligned letters in reverse of the order you collected them. The output
has five matches and one gap, so the score is 5 × 3 − 2 = 13 and the identity
is 5 ÷ 6 ≈ 83.3%.

## Turn an alignment into a name

Score the query against every reference and keep every top-scoring reference.
Use the first top hit to measure identity and how much of the query aligns.
For the name, start at kingdom and keep going while all the tied references
share the same known name. If they share a genus but disagree on species,
stop at genus. A short match can leave the query unassigned. Identity can
also shorten the name. For example, 91% meets the 90% family cutoff and falls
below the 95% genus cutoff.

The library search only needs a score for each reference. Two rows of the
grid are enough to calculate it, and Numba can compile the same loop to
speed up the search. The first top hit gets a full grid for traceback.
