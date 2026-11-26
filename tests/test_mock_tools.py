# These tests run the Week 12 tools on five synthetic genera and check that
# the original sequences are held out and result tables keep the shared format.

# Let Python find our own code in the src/ folder.
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import csv
import subprocess
import tempfile
import unittest

from fasta_tools import read_fasta, write_fasta
from taxonomy_tools import read_taxonomy_table

SCRIPTS = Path(__file__).resolve().parent.parent / "scripts"
FIXTURES = Path(__file__).resolve().parent / "fixtures_aligner"


def write_fake_library(folder):
    """Write three differently named references for each of five distinct sequences."""
    fasta = folder / "references.fasta"
    taxonomy = folder / "references.tsv"
    records = []
    with taxonomy.open("w", encoding="utf-8") as taxonomy_file:
        taxonomy_file.write("ref_id\tkingdom\tphylum\tclass\torder\tfamily\tgenus\tspecies\n")
        for genus_number, pair in enumerate(("AA", "CC", "GG", "TT", "AC"), start=1):
            genus = f"Genus{genus_number}"
            for species_number in range(1, 4):
                species = f"{genus} species{species_number}"
                reference_id = f"ref_{genus_number}_{species_number}"
                records.append((reference_id, pair * 50))
                taxonomy_file.write(f"{reference_id}\tA\tP\tC\tO\tF\t{genus}\t{species}\n")
    write_fasta(records, fasta)
    return fasta, taxonomy


def run_tool(script, *arguments):
    """Run one of the Week 12 CLIs and capture diagnostics for assertions."""
    return subprocess.run(
        [sys.executable, "-B", str(SCRIPTS / script), *arguments],
        text=True,
        capture_output=True,
    )


def read_rows(path):
    """Read the header and rows from an output TSV file."""
    with path.open(encoding="utf-8", newline="") as table:
        reader = csv.DictReader(table, delimiter="\t")
        return reader.fieldnames, list(reader)


class MockToolsTests(unittest.TestCase):
    """Exercise both command lines and verify the four held-out input files."""

    def test_five_genera_five_queries_two_settings(self):
        """Make a reproducible held-out set and evaluate it under two settings."""
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            fasta, taxonomy = write_fake_library(root)
            mock = root / "mock"
            command = (
                "--reference-fasta", str(fasta), "--reference-taxonomy", str(taxonomy),
                "--genera", "5", "--queries", "5", "--substitution-rate", "0.01", "--seed", "1",
            )
            first = run_tool("make_mock_queries.py", *command, "--output-folder", str(mock))
            self.assertEqual(first.returncode, 0, first.stderr)
            repeated = root / "repeated"
            repeat = run_tool("make_mock_queries.py", *command, "--output-folder", str(repeated))
            self.assertEqual(repeat.returncode, 0, repeat.stderr)
            for name in ("mini_library.fasta", "mini_library.tsv", "queries.fasta", "truth.tsv"):
                self.assertEqual((mock / name).read_bytes(), (repeated / name).read_bytes())
            self.check_holdouts(mock, fasta, taxonomy)

            results = root / "results"
            evaluated = run_tool(
                "evaluate_parameters.py", "--library-fasta", str(mock / "mini_library.fasta"),
                "--library-taxonomy", str(mock / "mini_library.tsv"), "--queries", str(mock / "queries.fasta"),
                "--truth", str(mock / "truth.tsv"), "--marker", "COI", "--output-folder", str(results),
                "--max-settings", "2",
            )
            self.assertEqual(evaluated.returncode, 0, evaluated.stderr)
            self.assertIn("COI: 5 queries", evaluated.stdout)
            self.check_results(results)

    def check_holdouts(self, mock, fasta, taxonomy):
        """Use each query's species to check its source, edit count, and remaining relatives."""
        originals = dict(read_fasta(fasta))
        original_names = read_taxonomy_table(taxonomy)
        mini = dict(read_fasta(mock / "mini_library.fasta"))
        kept_names = read_taxonomy_table(mock / "mini_library.tsv")
        queries = read_fasta(mock / "queries.fasta")
        truth = read_taxonomy_table(mock / "truth.tsv", id_column="query_id")
        # Three records for each of five genera, minus five distinct sources, leaves 10.
        self.assertEqual(len(mini), 10)
        self.assertEqual(len(queries), 5)
        self.assertEqual(set(mini), set(kept_names))
        source_by_species = {}
        for reference_id, names in original_names.items():
            source_by_species[names[6]] = reference_id
        kept_genera = set()
        for names in kept_names.values():
            kept_genera.add(names[5])
        for query_id, query in queries:
            names = truth[query_id]
            source_id = source_by_species[names[6]]
            self.assertNotIn(source_id, mini)
            self.assertIn(names[5], kept_genera)
            self.assertEqual(len(query), 100)
            edits = 0
            for original, copied in zip(originals[source_id], query):
                if original != copied:
                    edits += 1
            # 100 × 0.01 is exactly one substitution of a 100-letter sequence.
            self.assertEqual(edits, 1)

    def check_results(self, results):
        """Verify both exact headers and results computed from the five mock genera."""
        summary_header, summary = read_rows(results / "COI_parameter_comparison.tsv")
        detail_header, details = read_rows(results / "COI_query_details.tsv")
        self.assertEqual(
            summary_header,
            "match mismatch gap rank queries correct wrong unassigned percent_correct".split(),
        )
        self.assertEqual(
            detail_header,
            "match mismatch gap query_id best_ref_id percent_identity true_genus predicted_genus genus_result".split(),
        )
        # Two settings times seven ranks is 14. Two settings times five queries is 10.
        self.assertEqual(len(summary), 14)
        self.assertEqual(len(details), 10)
        self.assertEqual(tuple(summary[0][key] for key in ("match", "mismatch", "gap")), ("1", "-1", "-2"))
        self.assertEqual(tuple(summary[7][key] for key in ("match", "mismatch", "gap")), ("2", "-3", "-5"))
        for row in summary:
            if row["rank"] == "genus":
                # The surviving same-genus sequences differ by just one base. Every
                # other genus differs at least every second letter, so all five win.
                self.assertEqual((row["correct"], row["wrong"], row["unassigned"]), ("5", "0", "0"))
                self.assertEqual(float(row["percent_correct"]), 100)
            if row["rank"] == "species":
                # Each reference in a genus has a unique species. The true species
                # was removed along with its only reference, so zero can be correct.
                self.assertEqual(row["correct"], "0")
        for row in details:
            self.assertEqual(row["predicted_genus"], row["true_genus"])
            self.assertEqual(row["genus_result"], "correct")

    def test_evaluator_counts_wrong_and_unassigned(self):
        """Count an expected-genus match, a wrong name, and a low-coverage no-call."""
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            queries = root / "queries.fasta"
            truth = root / "truth.tsv"
            originals = dict(read_fasta(FIXTURES / "asvs.fasta"))
            write_fasta(
                [("right", originals["exact"]), ("wrong", originals["one_mismatch"]), ("none", originals["no_hit"])],
                queries,
            )
            truth.write_text(
                "query_id\tkingdom\tphylum\tclass\torder\tfamily\tgenus\tspecies\n"
                "right\tAnimalia\tExamplea\tFirst\tExampleales\tExampleidae\tExample\tExample alba\n"
                "wrong\tAnimalia\tExamplea\tFirst\tExampleales\tExampleidae\tUnexpected\tUnexpected alba\n"
                "none\tAnimalia\tExamplea\tFirst\tExampleales\tExampleidae\tExample\tExample alba\n",
                encoding="utf-8",
            )
            run = run_tool(
                "evaluate_parameters.py", "--library-fasta", str(FIXTURES / "references.fasta"),
                "--library-taxonomy", str(FIXTURES / "taxonomy.tsv"), "--queries", str(queries),
                "--truth", str(truth), "--marker", "ITS2", "--output-folder", str(root), "--max-settings", "1",
            )
            self.assertEqual(run.returncode, 0, run.stderr)
            header, rows = read_rows(root / "ITS2_parameter_comparison.tsv")
            genus = rows[5]
            # Example matches right, differs from Unexpected, and no name is given to none.
            self.assertEqual((genus["correct"], genus["wrong"], genus["unassigned"]), ("1", "1", "1"))
            self.assertAlmostEqual(float(genus["percent_correct"]), 100 / 3)
