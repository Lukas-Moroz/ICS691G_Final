# These tests use small handwritten sequences to check the project's FASTA
# reader, writer, and strand handling.

# Let Python find our own code in the src/ folder.
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import tempfile
import unittest

from fasta_tools import clean_sequence, read_fasta, reverse_complement, write_fasta


class FastaTests(unittest.TestCase):
    """Check record parsing, source line numbers, and the DNA helpers."""

    def test_read_wrapped_and_write_round_trip(self):
        """Read wrapped records and write the same pairs at a new line width."""
        with tempfile.TemporaryDirectory() as folder:
            source = Path(folder) / "source.fasta"
            output = Path(folder) / "output.fasta"
            source.write_text(">first extra words\na c\n\nGTu\n>second\nny\n", encoding="utf-8")
            # The two lines a c and GTu join to ACGTT after cleaning.
            expected = [("first", "ACGTT"), ("second", "NY")]
            self.assertEqual(read_fasta(source), expected)
            write_fasta(expected, output, line_width=3)
            # Five letters at width 3 produce a line of 3 and a line of 2.
            self.assertEqual(output.read_text(encoding="utf-8"), ">first\nACG\nTT\n>second\nNY\n")
            self.assertEqual(read_fasta(output), expected)

    def test_error_line_numbers(self):
        """Report sequence text, duplicate IDs, and empty records at their source lines."""
        cases = [
            ("\nAC\n", "Line 2"),
            (">a\nAC\n>a extra\nGT\n", "Line 3"),
            (">a\n\n>b\nAC\n", "Line 1"),
            (">a\nAC\n>b\n", "Line 3"),
        ]
        with tempfile.TemporaryDirectory() as folder:
            source = Path(folder) / "bad.fasta"
            for content, line in cases:
                with self.subTest(content=content):
                    source.write_text(content, encoding="utf-8")
                    with self.assertRaises(ValueError) as error:
                        read_fasta(source)
                    self.assertIn(line, str(error.exception))

    def test_clean_and_reverse_complement(self):
        """Apply the letter rules by hand and check that the strand swap is reversible."""
        self.assertEqual(clean_sequence(" a\tCu\n"), "ACT")
        # Reverse AACG to GCAA, then complement to CGTT.
        self.assertEqual(reverse_complement("AACG"), "CGTT")
        # Reverse to WSNHDVBMKYR, then swap each of the paired letters.
        self.assertEqual(reverse_complement("RYKMBVDHNSW"), "WSNDHBVKMRY")
        all_letters = "ACGTRYKMBVDHNSW"
        self.assertEqual(reverse_complement(reverse_complement(all_letters)), all_letters)
        with self.assertRaises(ValueError):
            reverse_complement("AZ")
