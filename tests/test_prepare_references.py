"""
test_prepare_references.py — Tests for scripts/04_prepare_references.py.

The first tests feed real-looking taxonomy lines from each library (SILVA, BOLD, DB4Q2)
through the cleaning rules. The last test builds a tiny fake .qza file (a zip file) and
runs a whole conversion on it. Every expected value was worked out by hand from the rules
at the top of 04_prepare_references.py.

Run all tests from the project folder:
    .venv/bin/python -m unittest discover -s tests -v
"""

import tempfile
import unittest
import zipfile
from pathlib import Path

from script_loader import load_script

prepare = load_script("04_prepare_references.py")


class TestNameCleaning(unittest.TestCase):

    def test_silva_line_with_uncultured_species(self):
        # SILVA style. "uncultured_bacterium" -> "uncultured bacterium" contains the whole
        # word "uncultured", so the species becomes blank (rule 3).
        text = ("d__Bacteria; p__Firmicutes; c__Clostridia; o__Lachnospirales; "
                "f__Lachnospiraceae; g__Blautia; s__uncultured_bacterium")
        self.assertEqual(prepare.parse_taxonomy_text(text),
                         ["Bacteria", "Firmicutes", "Clostridia", "Lachnospirales",
                          "Lachnospiraceae", "Blautia", ""])

    def test_silva_species_underscores_become_spaces(self):
        text = ("d__Bacteria; p__Proteobacteria; c__Gammaproteobacteria; o__Enterobacterales; "
                "f__Enterobacteriaceae; g__Escherichia-Shigella; s__Escherichia_coli")
        names = prepare.parse_taxonomy_text(text)
        self.assertEqual(names[5], "Escherichia-Shigella")
        self.assertEqual(names[6], "Escherichia coli")

    def test_bold_line_with_empty_ranks(self):
        # BOLD style: starts with "tax=", no spaces after ";", some ranks empty.
        text = "tax=k__Animalia;p__Annelida;c__Polychaeta;o__;f__Chaetopteridae;g__;s__"
        self.assertEqual(prepare.parse_taxonomy_text(text),
                         ["Animalia", "Annelida", "Polychaeta", "", "Chaetopteridae", "", ""])

    def test_bold_sp_species_becomes_blank(self):
        # "Bradysia sp." means "some Bradysia species", not a species name (rule 4).
        text = "tax=k__Animalia;p__Arthropoda;c__Insecta;o__Diptera;f__Sciaridae;g__Bradysia;s__Bradysia sp."
        names = prepare.parse_taxonomy_text(text)
        self.assertEqual(names[5], "Bradysia")
        self.assertEqual(names[6], "")

    def test_db4q2_epithet_gets_its_genus(self):
        # DB4Q2 writes only the second word of the species name (rule 5).
        text = ("k__Viridiplantae; p__Streptophyta; c__Magnoliopsida; o__Caryophyllales; "
                "f__Cactaceae; g__Mammillaria; s__multiceps")
        self.assertEqual(prepare.parse_taxonomy_text(text)[6], "Mammillaria multiceps")

    def test_whole_words_only(self):
        # "Corynebacterium" contains the letters "bacterium" but is a real genus, so it stays.
        # "Lachnospiraceae_bacterium" has "bacterium" as a separate word, so it is blanked.
        self.assertEqual(prepare.clean_name("g__Corynebacterium"), "Corynebacterium")
        self.assertEqual(prepare.clean_name("s__Lachnospiraceae_bacterium"), "")
        self.assertEqual(prepare.clean_name("o__Incertae_Sedis"), "")
        self.assertEqual(prepare.clean_name("s__gut_metagenome"), "")

    def test_short_taxonomy_is_padded_with_blanks(self):
        self.assertEqual(prepare.parse_taxonomy_text("k__Fungi; p__Ascomycota"),
                         ["Fungi", "Ascomycota", "", "", "", "", ""])

    def test_clean_sequence(self):
        # lowercase -> uppercase, U -> T, gap symbols "-" and "." removed, N kept.
        self.assertEqual(prepare.clean_sequence(" acgu-n.g \n"), "ACGTNG")

    def test_has_other_letters(self):
        self.assertFalse(prepare.has_other_letters("ACGTTGCA"))
        self.assertTrue(prepare.has_other_letters("ACGNT"))


class TestWholeConversionOnAFakeLibrary(unittest.TestCase):

    def make_fake_qza(self, folder, name, inner_path, text):
        """Write a zip file containing one text file, like a real .qza."""
        zip_path = folder / name
        with zipfile.ZipFile(zip_path, "w") as archive:
            archive.writestr(inner_path, text)
        return zip_path

    def test_convert_marker(self):
        # Three fake references:
        #   ref1: a normal bacterium                         -> kept
        #   ref2: its phylum is "uncultured", so blank       -> dropped (rule 7)
        #   ref3: sequence written over two lowercase lines  -> kept, joined, uppercased
        fasta_text = ">ref1 some description\nACGTACGT\n>ref2\nTTTTGGGG\n>ref3\nacgu\nacgt\n"
        taxonomy_text = ("Feature ID\tTaxon\n"
                         "ref1\td__Bacteria; p__Firmicutes; c__Bacilli; o__Lactobacillales; "
                         "f__Lactobacillaceae; g__Lactobacillus; s__Lactobacillus_reuteri\n"
                         "ref2\td__Bacteria; p__uncultured; c__; o__; f__; g__; s__\n"
                         "ref3\td__Bacteria; p__Proteobacteria; c__; o__; f__; g__; s__\n")
        with tempfile.TemporaryDirectory() as temporary_folder:
            folder = Path(temporary_folder)
            source = {
                "sequences_zip": self.make_fake_qza(folder, "seqs.qza", "abc123/data/dna-sequences.fasta", fasta_text),
                "sequences_inside": "/data/dna-sequences.fasta",
                "taxonomy_zip": self.make_fake_qza(folder, "tax.qza", "def456/data/taxonomy.tsv", taxonomy_text),
                "taxonomy_inside": "/data/taxonomy.tsv",
                "taxonomy_has_header": True,
            }
            kept, summary_lines = prepare.convert_marker("16S", source, folder / "out")

            self.assertEqual(kept, [("ref1", "ACGTACGT"), ("ref3", "ACGTACGT")])

            taxonomy_lines = (folder / "out" / "16S" / "reference_taxonomy.tsv").read_text().splitlines()
            self.assertEqual(taxonomy_lines[0], "ref_id\tkingdom\tphylum\tclass\torder\tfamily\tgenus\tspecies")
            self.assertEqual(taxonomy_lines[1], "ref1\tBacteria\tFirmicutes\tBacilli\tLactobacillales"
                                                "\tLactobacillaceae\tLactobacillus\tLactobacillus reuteri")
            self.assertEqual(taxonomy_lines[2], "ref3\tBacteria\tProteobacteria\t\t\t\t\t")

            fasta_lines = (folder / "out" / "16S" / "reference.fasta").read_text().splitlines()
            self.assertEqual(fasta_lines, [">ref1", "ACGTACGT", ">ref3", "ACGTACGT"])

            # With only 2 references kept, the "smoke" sample of up to 2,000 holds both.
            smoke_lines = (folder / "out" / "16S" / "smoke_reference.fasta").read_text().splitlines()
            self.assertEqual(smoke_lines, [">ref1", "ACGTACGT", ">ref3", "ACGTACGT"])


if __name__ == "__main__":
    unittest.main()
