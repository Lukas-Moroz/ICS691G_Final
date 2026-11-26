# These tests check which names survive disagreements and identity cutoffs.

# Let Python find our own code in the src/ folder.
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import tempfile
import unittest

from taxonomy_tools import (
    DEFAULT_IDENTITY_CUTOFFS,
    common_ancestor,
    lowest_named_rank,
    read_taxonomy_table,
    trim_by_identity,
)


class TaxonomyTests(unittest.TestCase):
    """Check the seven named ranks using made-up taxonomy rows."""

    def setUp(self):
        """Create a complete lineage for comparisons."""
        self.lineage = ["Animals", "P", "C", "O", "F", "G", "G alpha"]

    def test_read_taxonomy_table(self):
        """Read seven ordered names while keeping a blank species cell."""
        content = (
            "ref_id\tkingdom\tphylum\tclass\torder\tfamily\tgenus\tspecies\n"
            "ref1\tAnimals\tP\tC\tO\tF\tG\t\n"
        )
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "reference_taxonomy.tsv"
            path.write_text(content, encoding="utf-8")
            self.assertEqual(read_taxonomy_table(path), {"ref1": ["Animals", "P", "C", "O", "F", "G", ""]})

    def test_common_ancestor_stops_on_disagreement_or_blank(self):
        """Keep the six shared ranks for different species and only three for different orders."""
        sister_species = ["Animals", "P", "C", "O", "F", "G", "G beta"]
        other_order = ["Animals", "P", "C", "Other", "F", "G", "G alpha"]
        missing_order = ["Animals", "P", "C", "", "F", "G", "G alpha"]
        self.assertEqual(
            common_ancestor([self.lineage, sister_species]), ["Animals", "P", "C", "O", "F", "G", ""]
        )
        for other_lineage in (other_order, missing_order):
            self.assertEqual(
                common_ancestor([self.lineage, other_lineage]), ["Animals", "P", "C", "", "", "", ""]
            )
        with self.assertRaises(ValueError):
            common_ancestor([])

    def test_identity_cutoffs_include_the_boundary(self):
        """Keep family at 91% and genus at its inclusive cutoff of 95%."""
        # 91 >= 90 (family), but 91 < 95 (genus). Species also gets blanked.
        kept = trim_by_identity(self.lineage, 91, DEFAULT_IDENTITY_CUTOFFS)
        self.assertEqual(kept, ["Animals", "P", "C", "O", "F", "", ""])
        self.assertEqual(lowest_named_rank(kept), "family")
        # 95 equals the genus cutoff and stays below the species cutoff of 98.
        kept = trim_by_identity(self.lineage, 95, DEFAULT_IDENTITY_CUTOFFS)
        self.assertEqual(lowest_named_rank(kept), "genus")
        self.assertEqual(lowest_named_rank([""] * 7), "unassigned")
