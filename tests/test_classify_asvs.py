# These tests exercise the ASV classifier's command line with synthetic
# alignments and check the output consumed by the data pipeline.

# Let Python find our own code in the src/ folder.
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import csv
import subprocess
import tempfile
import unittest

from classify_asvs import ClassifierSettings, classify_one, load_reference_library
from fasta_tools import read_fasta, reverse_complement

FIXTURES = Path(__file__).resolve().parent / "fixtures_aligner"
CLASSIFIER = Path(__file__).resolve().parent.parent / "src" / "classify_asvs.py"
EXPECTED_HEADER = (
    "asv_id\tbest_ref_id\tn_tied_refs\tstrand\tscore\tpercent_identity\tquery_coverage\t"
    "alignment_length\tkingdom\tphylum\tclass\torder\tfamily\tgenus\tspecies\t"
    "lowest_rank\tmatch\tmismatch\tgap"
)


def run_classifier(output, *extra, taxonomy_path=FIXTURES / "taxonomy.tsv"):
    """Run the CLI with the fixture library and capture status and diagnostics."""
    return subprocess.run(
        [
            sys.executable, "-B", str(CLASSIFIER), "--asvs", str(FIXTURES / "asvs.fasta"),
            "--reference-fasta", str(FIXTURES / "references.fasta"),
            "--reference-taxonomy", str(taxonomy_path), "--output", str(output), *extra,
        ],
        capture_output=True,
        text=True,
    )


def read_classifications(output):
    """Read the ordered output rows from an existing classifications file."""
    with output.open(encoding="utf-8", newline="") as classifications:
        return list(csv.DictReader(classifications, delimiter="\t"))


class ClassifierTests(unittest.TestCase):
    """Check score, assignment, strand, and resumable CLI behavior."""

    def test_fixtures_and_exact_header(self):
        """Classify all four ASVs and verify the shared TSV format."""
        with tempfile.TemporaryDirectory() as folder:
            output = Path(folder) / "classifications.tsv"
            run = run_classifier(output)
            self.assertEqual(run.returncode, 0, run.stderr)
            self.assertEqual(output.read_text(encoding="utf-8").splitlines()[0], EXPECTED_HEADER)
            exact, mismatch, tie, no_hit = read_classifications(output)
            self.assertEqual(len(run.stdout.splitlines()), 4)

        # The six ten-base blocks are identical, so 60 × 2 = 120.
        self.assertEqual((exact["best_ref_id"], int(exact["score"])), ("ref_exact", 120))
        self.assertEqual(float(exact["percent_identity"]), 100)
        self.assertEqual((exact["lowest_rank"], exact["species"]), ("species", "Example alba"))
        # One letter changes inside block 3. 59 × 2 - 3 = 115, with 59/60 identity.
        self.assertEqual((mismatch["best_ref_id"], int(mismatch["score"])), ("ref_exact", 115))
        self.assertAlmostEqual(float(mismatch["percent_identity"]), 5900 / 60)
        self.assertEqual(float(mismatch["query_coverage"]), 100)
        self.assertEqual(mismatch["species"], "Example alba")
        # Both Tie references match all four ten-base blocks. 40 × 2 = 80.
        self.assertEqual((tie["best_ref_id"], int(tie["n_tied_refs"])), ("ref_tie_first", 2))
        self.assertEqual(int(tie["score"]), 80)
        self.assertEqual((tie["lowest_rank"], tie["genus"], tie["species"]), ("genus", "Tie", ""))
        # Every reference can match an isolated A, C, or G for 2 points. The runs
        # of T in between cost at least 3 per letter, so only 1/40 bases is covered.
        self.assertEqual((int(no_hit["score"]), int(no_hit["n_tied_refs"])), (2, 6))
        self.assertEqual((no_hit["lowest_rank"], float(no_hit["query_coverage"])), ("unassigned", 2.5))

    def test_resume(self):
        """Write two rows, resume through the end, and keep exactly one row per ASV."""
        with tempfile.TemporaryDirectory() as folder:
            output = Path(folder) / "classifications.tsv"
            first = run_classifier(output, "--limit", "2")
            self.assertEqual(first.returncode, 0, first.stderr)
            # The CLI counts the two newly written rows toward --limit.
            self.assertEqual(len(read_classifications(output)), 2)
            resumed = run_classifier(output)
            self.assertEqual(resumed.returncode, 0, resumed.stderr)
            ids = []
            for row in read_classifications(output):
                ids.append(row["asv_id"])
            self.assertEqual(ids, ["exact", "one_mismatch", "tie", "no_hit"])
            self.assertEqual(output.read_text(encoding="utf-8").splitlines().count(EXPECTED_HEADER), 1)
            self.assertEqual(len(resumed.stdout.splitlines()), 2)

    def test_missing_taxonomy_is_an_error(self):
        """Stop before writing classifications and report the first five missing IDs."""
        with tempfile.TemporaryDirectory() as folder:
            output = Path(folder) / "classifications.tsv"
            taxonomy_path = Path(folder) / "taxonomy.tsv"
            header = (FIXTURES / "taxonomy.tsv").read_text(encoding="utf-8").splitlines()[0]
            taxonomy_path.write_text(header + "\n", encoding="utf-8")
            run = run_classifier(output, taxonomy_path=taxonomy_path)
            self.assertNotEqual(run.returncode, 0)
            self.assertIn("ref_exact, ref_tie_first, ref_tie_second, ref_other_1, ref_other_2", run.stderr)
            self.assertNotIn("ref_other_3", run.stderr)
            self.assertFalse(output.exists())

    def test_reverse_strand_and_partial_query_coverage(self):
        """Recover a reverse-strand exact hit and use ASV slice length for coverage."""
        library = load_reference_library(FIXTURES / "references.fasta", FIXTURES / "taxonomy.tsv")
        exact = read_fasta(FIXTURES / "asvs.fasta")[0][1]
        result = classify_one("reverse", reverse_complement(exact), library, ClassifierSettings(both_strands=True))
        # On the reverse strand all 60 letters match for 60 × 2 = 120.
        self.assertEqual((result["strand"], result["score"], result["query_coverage"]), ("-", 120, 100))
        result = classify_one("partial", exact + "T" * 20, library)
        # The 60 matched bases cover 60/80 = 75% of the query, below the 80% default.
        self.assertEqual((result["query_coverage"], result["lowest_rank"]), (75, "unassigned"))
