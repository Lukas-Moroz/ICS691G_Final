# Smith–Waterman local alignment
# The full grid reconstructs the winning alignment.
# The compiled two-row version scores a whole reference library.

import numba
import numpy


def letter_score(a, b, match, mismatch):
    """Points for lining up two letters. Ambiguous letters like N never count as a match."""
    if a == b and a in "ACGT":
        return match
    return mismatch


def align(seq1, seq2, match=2, mismatch=-3, gap=-5):
    """Return the best local alignment of seq1 and seq2 as a dictionary."""
    rows = len(seq1) + 1
    cols = len(seq2) + 1
    grid = []
    for i in range(rows):
        grid.append([0] * cols)

    # 1. Fill the grid using the best of zero, a substitution, or a gap.
    best_score = 0
    best_i = 0
    best_j = 0
    for i in range(1, rows):
        for j in range(1, cols):
            diagonal = grid[i - 1][j - 1] + letter_score(seq1[i - 1], seq2[j - 1], match, mismatch)
            up = grid[i - 1][j] + gap
            left = grid[i][j - 1] + gap
            grid[i][j] = max(0, diagonal, up, left)
            if grid[i][j] > best_score:
                best_score = grid[i][j]
                best_i = i
                best_j = j

    # 2. Trace back from the highest cell and stop at zero.
    top = ""
    bottom = ""
    i = best_i
    j = best_j
    while grid[i][j] > 0:
        if grid[i][j] == grid[i - 1][j - 1] + letter_score(seq1[i - 1], seq2[j - 1], match, mismatch):
            top = seq1[i - 1] + top
            bottom = seq2[j - 1] + bottom
            i = i - 1
            j = j - 1
        elif grid[i][j] == grid[i - 1][j] + gap:
            top = seq1[i - 1] + top
            bottom = "-" + bottom
            i = i - 1
        else:
            top = "-" + top
            bottom = seq2[j - 1] + bottom
            j = j - 1

    # 3. Count the exact matches to get percent identity.
    matches = 0
    for k in range(len(top)):
        if top[k] == bottom[k] and top[k] in "ACGT":
            matches = matches + 1
    identity = 0.0
    if len(top) > 0:
        identity = 100.0 * matches / len(top)

    # seq1[start1:end1] is the aligned part of seq1 (same for seq2).
    return {"score": best_score, "top": top, "bottom": bottom,
            "start1": i, "end1": best_i, "start2": j, "end2": best_j,
            "matches": matches, "length": len(top), "identity": identity}


# Compiled library search

def encode(sequence):
    """Turn letters into numbers (A=0 C=1 G=2 T=3, anything else=4) for numba."""
    # A lookup table with one slot per possible byte (0-255); most slots mean "other".
    lookup = numpy.full(256, 4, dtype=numpy.int8)
    lookup[ord("A")] = 0
    lookup[ord("C")] = 1
    lookup[ord("G")] = 2
    lookup[ord("T")] = 3
    letters_as_bytes = numpy.frombuffer(sequence.encode("ascii"), dtype=numpy.uint8)
    return lookup[letters_as_bytes]  # look up every letter at once


@numba.njit
def best_score(seq1, seq2, match, mismatch, gap):
    """Same grid as align(), but keep only two rows: we only need the best score."""
    previous = numpy.zeros(len(seq2) + 1, dtype=numpy.int32)
    current = numpy.zeros(len(seq2) + 1, dtype=numpy.int32)
    best = 0
    for i in range(1, len(seq1) + 1):
        for j in range(1, len(seq2) + 1):
            if seq1[i - 1] == seq2[j - 1] and seq1[i - 1] < 4:
                diagonal = previous[j - 1] + match
            else:
                diagonal = previous[j - 1] + mismatch
            up = previous[j] + gap
            left = current[j - 1] + gap
            current[j] = max(0, diagonal, up, left)
            if current[j] > best:
                best = current[j]
        previous, current = current, previous
    return best


@numba.njit(parallel=True)
def score_all(query, library, starts, ends, match, mismatch, gap):
    """Score the query against every reference. All references sit end to end in
    `library`; reference k is library[starts[k]:ends[k]]. prange spreads the
    references over all CPU cores."""
    scores = numpy.zeros(len(starts), dtype=numpy.int32)
    for k in numba.prange(len(starts)):
        scores[k] = best_score(query, library[starts[k]:ends[k]], match, mismatch, gap)
    return scores
