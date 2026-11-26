# Smith-Waterman finds the highest-scoring pair of local sequence slices.
# The full matrix teaches and reconstructs the alignment. Two rows suffice
# when the classifier only needs a score.

from dataclasses import dataclass

BASES = "ACGT"


@dataclass
class Alignment:
    """Describe a local alignment with zero-based, end-exclusive coordinates."""

    score: int
    aligned_seq1: str
    aligned_seq2: str
    start1: int
    end1: int
    start2: int
    end2: int
    matches: int
    mismatches: int
    gaps: int
    alignment_length: int

    @property
    def percent_identity(self):
        """Return the percentage of all alignment columns that are exact matches."""
        if self.alignment_length == 0:
            return 0.0
        return 100.0 * self.matches / self.alignment_length

    def pretty(self):
        """Return both aligned strings with a bar below each matching base."""
        markers = []
        for base1, base2 in zip(self.aligned_seq1, self.aligned_seq2):
            if base1 == base2 and base1 in BASES:
                markers.append("|")
            else:
                markers.append(" ")
        return "\n".join((self.aligned_seq1, "".join(markers), self.aligned_seq2))


def check_scoring(match, mismatch, gap):
    """Raise ValueError unless a match adds points and both penalties subtract them."""
    if not (match > 0 and mismatch < 0 and gap < 0):
        raise ValueError("Scoring requires match > 0, mismatch < 0, and gap < 0")


def substitution_score(a, b, match, mismatch):
    """Score two letters, with exact matches limited to the four unambiguous bases."""
    if a == b and a in BASES:
        return match
    return mismatch


def build_score_matrix(seq1, seq2, match, mismatch, gap):
    """Return the full score matrix and the score, row, and column of its first maximum."""
    check_scoring(match, mismatch, gap)
    score_matrix = []
    for row in range(len(seq1) + 1):
        score_matrix.append([0] * (len(seq2) + 1))
    best_score = best_row = best_col = 0

    for row, base1 in enumerate(seq1, start=1):
        for col, base2 in enumerate(seq2, start=1):
            diagonal = score_matrix[row - 1][col - 1] + substitution_score(base1, base2, match, mismatch)
            up = score_matrix[row - 1][col] + gap
            left = score_matrix[row][col - 1] + gap
            # Zero lets the next alignment start fresh at any position.
            score = max(0, diagonal, up, left)
            score_matrix[row][col] = score
            if score > best_score:
                best_score, best_row, best_col = score, row, col

    return score_matrix, best_score, best_row, best_col


def trace_back(seq1, seq2, score_matrix, best_row, best_col, match, mismatch, gap):
    """Walk from the best cell to zero and return both aligned strings and their starts."""
    row, col = best_row, best_col
    aligned1 = []
    aligned2 = []
    while score_matrix[row][col] > 0:
        base1 = seq1[row - 1]
        base2 = seq2[col - 1]
        diagonal = score_matrix[row - 1][col - 1] + substitution_score(base1, base2, match, mismatch)
        # The order here resolves ties reproducibly.
        if score_matrix[row][col] == diagonal:
            aligned1.append(base1)
            aligned2.append(base2)
            row -= 1
            col -= 1
        elif score_matrix[row][col] == score_matrix[row - 1][col] + gap:
            aligned1.append(base1)
            aligned2.append("-")
            row -= 1
        else:
            aligned1.append("-")
            aligned2.append(base2)
            col -= 1

    return "".join(reversed(aligned1)), "".join(reversed(aligned2)), row, col


def count_columns(aligned1, aligned2):
    """Count matches, mismatches, and gaps across the two aligned strings."""
    matches = mismatches = gaps = 0
    for base1, base2 in zip(aligned1, aligned2):
        if base1 == "-" or base2 == "-":
            gaps += 1
        elif base1 == base2 and base1 in BASES:
            matches += 1
        else:
            mismatches += 1
    return matches, mismatches, gaps


def align(seq1, seq2, match=2, mismatch=-3, gap=-5):
    """Find the best local alignment and return its strings, coordinates, and counts."""
    score_matrix, score, end1, end2 = build_score_matrix(seq1, seq2, match, mismatch, gap)
    aligned1, aligned2, start1, start2 = trace_back(
        seq1, seq2, score_matrix, end1, end2, match, mismatch, gap
    )
    matches, mismatches, gaps = count_columns(aligned1, aligned2)
    return Alignment(
        score, aligned1, aligned2, start1, end1, start2, end2,
        matches, mismatches, gaps, len(aligned1),
    )


def best_score_only(seq1, seq2, match=2, mismatch=-3, gap=-5):
    """Find the local alignment score using only the current and previous matrix rows."""
    check_scoring(match, mismatch, gap)
    previous_row = [0] * (len(seq2) + 1)
    current_row = [0] * (len(seq2) + 1)
    best_score = 0

    for row in range(len(seq1)):
        for col in range(1, len(seq2) + 1):
            score_change = substitution_score(seq1[row], seq2[col - 1], match, mismatch)
            diagonal = previous_row[col - 1] + score_change
            up = previous_row[col] + gap
            left = current_row[col - 1] + gap
            score = max(0, diagonal, up, left)
            current_row[col] = score
            if score > best_score:
                best_score = score
        # Each row gets overwritten on the next pass, except for its zero border.
        previous_row, current_row = current_row, previous_row

    return best_score


def format_matrix(seq1, seq2, score_matrix):
    """Return a small matrix as text, with the sequence letters labeling its axes."""
    largest_score = 0
    for row in score_matrix:
        largest_score = max(largest_score, max(row))
    width = len(str(largest_score)) + 1
    header = [" " * width]
    for label in "-" + seq2:
        header.append(label.rjust(width))
    lines = ["".join(header)]
    for label, row in zip("-" + seq1, score_matrix):
        cells = []
        for score in row:
            cells.append(str(score).rjust(width))
        lines.append(label.rjust(width) + "".join(cells))
    return "\n".join(lines)
