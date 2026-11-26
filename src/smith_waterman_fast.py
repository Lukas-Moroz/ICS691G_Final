# This is the compiled, score-only version of Smith-Waterman. The classifier
# uses it to search many references while Python handles the winning traceback.

import numba
import numpy

BASE_CODES = {"A": 0, "C": 1, "G": 2, "T": 3}


def encode_sequence(seq):
    """Encode a sequence as int8 values, with code 4 for all ambiguous letters."""
    encoded = numpy.empty(len(seq), dtype=numpy.int8)
    for position, base in enumerate(seq):
        encoded[position] = BASE_CODES.get(base, 4)
    return encoded


@numba.njit
def best_score_only_fast(seq1, seq2, match=2, mismatch=-3, gap=-5):
    """Find the best local score using two rows and two encoded sequences."""
    if not (match > 0 and mismatch < 0 and gap < 0):
        raise ValueError("Scoring requires match > 0, mismatch < 0, and gap < 0")
    previous_row = numpy.zeros(len(seq2) + 1, dtype=numpy.int64)
    current_row = numpy.zeros(len(seq2) + 1, dtype=numpy.int64)
    best_score = 0

    # The two-row loop uses the same recipe, only the engine changes.
    for row in range(len(seq1)):
        for col in range(1, len(seq2) + 1):
            base1 = seq1[row]
            base2 = seq2[col - 1]
            score_change = mismatch
            if base1 == base2 and 0 <= base1 < 4:
                score_change = match
            diagonal = previous_row[col - 1] + score_change
            up = previous_row[col] + gap
            left = current_row[col - 1] + gap
            score = max(0, diagonal, up, left)
            current_row[col] = score
            if score > best_score:
                best_score = score
        previous_row, current_row = current_row, previous_row

    return best_score
