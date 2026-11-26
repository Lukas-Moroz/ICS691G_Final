# These tests check Smith-Waterman with hand-worked examples and with general
# properties across randomly chosen short strings.

# Let Python find our own code in the src/ folder.
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import random
import unittest

from smith_waterman import align, best_score_only, build_score_matrix, check_scoring


# Each case gives the sequences, scoring, score, aligned strings, slice
# coordinates, counts (match, mismatch, gap), and identity.
WORKED_CASES = [
    # Five matches at 3 and one gap at -2 give 13, with 5/6 matching.
    ("TGTTACGG", "GGTTGACTA", (3, -3, -2), 13, ("GTT-AC", "GTTGAC"),
     (1, 6, 1, 7), (5, 0, 1), 500 / 6),
    # Eight matches at 2 give 16 and identity is 8/8.
    ("ACGTACGT", "ACGTACGT", (2, -3, -5), 16, ("ACGTACGT", "ACGTACGT"),
     (0, 8, 0, 8), (8, 0, 0), 100),
    # Every substitution costs 3 and each gap costs 5, so the best score is zero.
    ("AAAA", "TTTT", (2, -3, -5), 0, ("", ""),
     (0, 0, 0, 0), (0, 0, 0), 0),
    # Four matches at 2 give 8 after skipping the three-letter prefix.
    ("ACGT", "TTTACGTTT", (2, -3, -5), 8, ("ACGT", "ACGT"),
     (0, 4, 3, 7), (4, 0, 0), 100),
    # Seven matches at 2 and one mismatch at -3 give 11, with 7/8 matching.
    ("ACGTACGT", "ACGTTCGT", (2, -3, -5), 11, ("ACGTACGT", "ACGTTCGT"),
     (0, 8, 0, 8), (7, 1, 0), 87.5),
    # Nine matches at 2 and one gap at -5 give 13, with 9/10 matching.
    ("ACGTACGTAC", "ACGTCGTAC", (2, -3, -5), 13, ("ACGTACGTAC", "ACGT-CGTAC"),
     (0, 10, 0, 9), (9, 0, 1), 90),
    # Nine matches at 2 and one gap at -2 give 16, with 9/10 matching.
    ("ACGTACGTAC", "ACGTCGTAC", (2, -3, -2), 16, ("ACGTACGTAC", "ACGT-CGTAC"),
     (0, 10, 0, 9), (9, 0, 1), 90),
]


def random_sequence(generator, max_length):
    """Draw zero or more letters, including ambiguous N, for alignment tests."""
    letters = []
    for position in range(generator.randint(0, max_length)):
        letters.append(generator.choice("ACGTN"))
    return "".join(letters)


def score_columns(alignment, match, mismatch, gap):
    """Independently add the points for each column of an alignment."""
    score = 0
    for base1, base2 in zip(alignment.aligned_seq1, alignment.aligned_seq2):
        if "-" in (base1, base2):
            score += gap
        elif base1 == base2 and base1 in ("A", "C", "G", "T"):
            score += match
        else:
            score += mismatch
    return score


class SmithWatermanTests(unittest.TestCase):
    """Check the local alignment score, coordinates, and reconstructed columns."""

    def test_hand_worked_cases(self):
        """Compare all seven examples with the hand-worked table."""
        for seq1, seq2, scoring, score, strings, coordinates, counts, identity in WORKED_CASES:
            with self.subTest(seq1=seq1, seq2=seq2, scoring=scoring):
                result = align(seq1, seq2, *scoring)
                self.assertEqual(result.score, score)
                self.assertEqual((result.aligned_seq1, result.aligned_seq2), strings)
                self.assertEqual((result.start1, result.end1, result.start2, result.end2), coordinates)
                self.assertEqual((result.matches, result.mismatches, result.gaps), counts)
                self.assertEqual(result.alignment_length, sum(counts))
                self.assertAlmostEqual(result.percent_identity, identity)
                self.assertEqual(best_score_only(seq1, seq2, *scoring), score)

    def test_first_best_cell_and_pretty_alignment(self):
        """Check the maximum coordinates and the positions of the five match bars."""
        seq1, seq2 = "TGTTACGG", "GGTTGACTA"
        matrix, score, row, col = build_score_matrix(seq1, seq2, 3, -3, -2)
        # TGTTAC ends at row 6 and GGTTGAC ends at column 7, with 5×3 - 2 = 13.
        self.assertEqual((score, row, col), (13, 6, 7))
        self.assertEqual(matrix[0], [0] * (len(seq2) + 1))
        for matrix_row in matrix:
            self.assertEqual(matrix_row[0], 0)
        self.assertEqual(align(seq1, seq2, 3, -3, -2).pretty(), "GTT-AC\n||| ||\nGTTGAC")
        # Both A letters score 2 against the single A. The first cell wins.
        self.assertEqual(build_score_matrix("AA", "A", 2, -3, -5)[1:], (2, 1, 1))
        # An N is ambiguous in both strings, so it cannot start a positive alignment.
        self.assertEqual(align("N", "N").score, 0)

    def test_bad_scoring(self):
        """Reject zero and wrong-sign scoring settings before alignment."""
        for scoring in ((0, -3, -5), (-2, -3, -5), (2, 0, -5), (2, 3, -5), (2, -3, 0), (2, -3, 5)):
            with self.subTest(scoring=scoring):
                with self.assertRaises(ValueError):
                    check_scoring(*scoring)
                with self.assertRaises(ValueError):
                    align("A", "A", *scoring)
                with self.assertRaises(ValueError):
                    best_score_only("A", "A", *scoring)

    def test_random_pairs(self):
        """Check 300 deterministic pairs for symmetry, score, and valid traceback."""
        generator = random.Random(73)
        for pair in range(300):
            seq1 = random_sequence(generator, 40)
            seq2 = random_sequence(generator, 40)
            scoring = (generator.randint(1, 5), -generator.randint(1, 5), -generator.randint(1, 5))
            with self.subTest(pair=pair, seq1=seq1, seq2=seq2, scoring=scoring):
                result = align(seq1, seq2, *scoring)
                self.assertEqual(best_score_only(seq1, seq2, *scoring), result.score)
                self.assertGreaterEqual(result.score, 0)
                self.assertEqual(align(seq2, seq1, *scoring).score, result.score)
                self.assertEqual(len(result.aligned_seq1), len(result.aligned_seq2))
                self.assertEqual(result.aligned_seq1.replace("-", ""), seq1[result.start1:result.end1])
                self.assertEqual(result.aligned_seq2.replace("-", ""), seq2[result.start2:result.end2])
                self.assertEqual(score_columns(result, *scoring), result.score)
