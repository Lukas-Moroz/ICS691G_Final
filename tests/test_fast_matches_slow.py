# These tests check that compiled scoring preserves the original alignment
# and classifier behavior on worked examples and reproducible random sequences.

# Let Python find our own code in the src/ folder.
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import random
import unittest

from classify_asvs import ClassifierSettings, classify_one, load_reference_library
from fasta_tools import read_fasta, reverse_complement
from smith_waterman import best_score_only
from smith_waterman_fast import best_score_only_fast, encode_sequence
from test_classify_asvs import FIXTURES
from test_smith_waterman import WORKED_CASES, random_sequence


class FastAlignmentTests(unittest.TestCase):
    """Compare compiled and Python scores, including ambiguous bases and ties."""

    def test_encoding_and_worked_scores(self):
        """Check the code for every letter and the seven hand-worked scores."""
        encoded = encode_sequence("ACGTNRY")
        self.assertEqual(encoded.dtype.name, "int8")
        # A, C, G, T have indices 0 to 3. Each remaining letter maps to 4.
        self.assertEqual(encoded.tolist(), [0, 1, 2, 3, 4, 4, 4])
        for seq1, seq2, scoring, score, *details in WORKED_CASES:
            with self.subTest(seq1=seq1, seq2=seq2, scoring=scoring):
                self.assertEqual(best_score_only_fast(encode_sequence(seq1), encode_sequence(seq2), *scoring), score)
        # N against N gets a mismatch, so the score floor is zero.
        self.assertEqual(best_score_only_fast(encode_sequence("N"), encode_sequence("N")), 0)

    def test_random_pairs_match_python(self):
        """Compare scores on 1,000 pairs with lengths between 0 and 300."""
        generator = random.Random(43)
        for pair in range(1000):
            seq1 = random_sequence(generator, 300)
            seq2 = random_sequence(generator, 300)
            scoring = (generator.randint(1, 5), -generator.randint(1, 5), -generator.randint(1, 5))
            with self.subTest(pair=pair, scoring=scoring):
                fast = best_score_only_fast(encode_sequence(seq1), encode_sequence(seq2), *scoring)
                self.assertEqual(fast, best_score_only(seq1, seq2, *scoring))

    def test_classification_keeps_strands_and_ties(self):
        """Compare complete classification rows with and without pre-encoded references."""
        fasta = FIXTURES / "references.fasta"
        taxonomy = FIXTURES / "taxonomy.tsv"
        slow_library = load_reference_library(fasta, taxonomy)
        fast_library = load_reference_library(fasta, taxonomy, fast=True)
        settings = ClassifierSettings(both_strands=True)
        for query_id, query in read_fasta(FIXTURES / "asvs.fasta"):
            reversed_query = reverse_complement(query)
            self.assertEqual(
                classify_one(query_id, reversed_query, fast_library, settings),
                classify_one(query_id, reversed_query, slow_library, settings),
            )
