# Pipeline tests
# Check alignment, reference labels, taxonomy ties, and bird comparisons.
# Run with python -m unittest discover -s tests -v from the project root.

import importlib
import random
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))

from classifier import classify, load_references
from smith_waterman import align, best_score, encode

prepare_references = importlib.import_module("04_prepare_references")
compare_birds = importlib.import_module("10_compare_birds")
compare_to_paper = importlib.import_module("11_compare_to_paper")


class SmithWatermanTests(unittest.TestCase):

    def test_hand_worked_examples(self):
        # (seq1, seq2, match, mismatch, gap, expected score, aligned seq1, aligned seq2)
        examples = [
            # 5 matches x 3, one gap -2 = 13
            ("TGTTACGG", "GGTTGACTA", 3, -3, -2, 13, "GTT-AC", "GTTGAC"),
            # 8 matches x 2 = 16
            ("ACGTACGT", "ACGTACGT", 2, -3, -5, 16, "ACGTACGT", "ACGTACGT"),
            # nothing matches: score 0, empty alignment
            ("AAAA", "TTTT", 2, -3, -5, 0, "", ""),
            # 7 matches x 2, one mismatch -3 = 11
            ("ACGTACGT", "ACGTTCGT", 2, -3, -5, 11, "ACGTACGT", "ACGTTCGT"),
            # 9 matches x 2, one gap -5 = 13
            ("ACGTACGTAC", "ACGTCGTAC", 2, -3, -5, 13, "ACGTACGTAC", "ACGT-CGTAC"),
        ]
        for seq1, seq2, match, mismatch, gap, score, top, bottom in examples:
            result = align(seq1, seq2, match, mismatch, gap)
            self.assertEqual(result["score"], score)
            self.assertEqual(result["top"], top)
            self.assertEqual(result["bottom"], bottom)

    def test_local_alignment_skips_the_ends(self):
        # ACGT is found inside TTTACGTTT at positions 3 to 7.
        result = align("ACGT", "TTTACGTTT")
        self.assertEqual((result["start2"], result["end2"]), (3, 7))
        self.assertEqual(result["identity"], 100.0)

    def test_fast_version_gives_the_same_score(self):
        generator = random.Random(1)
        for k in range(200):
            seq1 = ""
            seq2 = ""
            for i in range(generator.randint(1, 30)):
                seq1 = seq1 + generator.choice("ACGTN")
            for i in range(generator.randint(1, 30)):
                seq2 = seq2 + generator.choice("ACGTN")
            slow = align(seq1, seq2, 2, -3, -5)["score"]
            fast = best_score(encode(seq1), encode(seq2), 2, -3, -5)
            self.assertEqual(slow, fast)


class ClassifierTests(unittest.TestCase):

    def test_tied_references_keep_only_shared_names(self):
        # ref1 and ref2 are the same sequence but different species of one genus:
        # the ASV matches both perfectly, so it is named only to the genus.
        sequence = "ACGTTGCAAGGCTTACCGATCGATTGCA"
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)
            (folder / "reference.fasta").write_text(
                ">ref1\n" + sequence + "\n>ref2\n" + sequence + "\n>ref3\nTTTTTTTTTTTTTTTTTTTT\n")
            (folder / "reference_taxonomy.tsv").write_text(
                "ref_id\tkingdom\tphylum\tclass\torder\tfamily\tgenus\tspecies\n"
                "ref1\tAnimalia\tArthropoda\tInsecta\tDiptera\tMuscidae\tMusca\tMusca domestica\n"
                "ref2\tAnimalia\tArthropoda\tInsecta\tDiptera\tMuscidae\tMusca\tMusca autumnalis\n"
                "ref3\tAnimalia\tChordata\tAves\tPasseriformes\tFringillidae\tLoxops\tLoxops mana\n")
            refs = load_references(folder)
            row = classify(sequence, refs)
        self.assertEqual(row["n_tied_refs"], 2)
        self.assertEqual(row["genus"], "Musca")
        self.assertEqual(row["species"], "")
        self.assertEqual(row["lowest_rank"], "genus")


class ReferenceNameTests(unittest.TestCase):

    def test_labels_decide_the_column(self):
        # The class and order are missing, but Bacillus must still land in the genus column.
        names = prepare_references.parse_taxonomy("d__Bacteria; p__Firmicutes; g__Bacillus; s__Bacillus_subtilis")
        self.assertEqual(names, ["Bacteria", "Firmicutes", "", "", "", "Bacillus", "Bacillus subtilis"])

    def test_cleaning_rules(self):
        names = prepare_references.parse_taxonomy("k__Plantae; p__Streptophyta; c__; o__; f__; g__Mammillaria; s__multiceps")
        self.assertEqual(names[6], "Mammillaria multiceps")
        names = prepare_references.parse_taxonomy("d__Bacteria; p__Firmicutes; c__; o__; f__; g__Blautia; s__uncultured_bacterium")
        self.assertEqual(names[6], "")
        names = prepare_references.parse_taxonomy("k__Animalia; p__Arthropoda; c__; o__; f__; g__Bradysia; s__Bradysia_sp.")
        self.assertEqual(names[6], "")


class CompareBirdsTests(unittest.TestCase):

    def test_paper_taxon_exclusions(self):
        names = dict.fromkeys(compare_birds.RANKS, "")
        names["kingdom"] = "Bacteria"
        self.assertTrue(compare_birds.is_target_taxon("16S", names))
        for contaminant in ("Chloroplast", "Mitochondria"):
            names["order"] = contaminant
            self.assertFalse(compare_birds.is_target_taxon("16S", names))
        names["order"] = ""
        names["kingdom"] = "Archaea"
        self.assertFalse(compare_birds.is_target_taxon("16S", names))
        names["kingdom"] = "Fungi"
        self.assertFalse(compare_birds.is_target_taxon("COI", names))
        self.assertTrue(compare_birds.is_target_taxon("ITS2", names))

    def test_jaccard(self):
        # shared {b, c} = 2, either {a, b, c, d} = 4, distance = 1 - 2/4 = 0.5
        self.assertEqual(compare_birds.jaccard_distance({"a", "b", "c"}, {"b", "c", "d"}), 0.5)

    def test_permanova(self):
        # Birds 0,1 in group A and 2,3 in group B. Same group: distance 0.2. Different: 0.8.
        # total  = (0.2^2 + 0.2^2 + 4 x 0.8^2) / 4 = 2.64 / 4 = 0.66
        # within = 0.2^2 / 2 + 0.2^2 / 2 = 0.04
        # R2 = (0.66 - 0.04) / 0.66 = 0.9394     F = (0.62 / 1) / (0.04 / 2) = 31
        matrix = [[0, 0.2, 0.8, 0.8], [0.2, 0, 0.8, 0.8], [0.8, 0.8, 0, 0.2], [0.8, 0.8, 0.2, 0]]
        r2, f = compare_birds.permanova(matrix, ["A", "A", "B", "B"])
        self.assertAlmostEqual(r2, 0.62 / 0.66)
        self.assertAlmostEqual(f, 31)

    def test_controlled_shuffle_stays_inside_blocks(self):
        # Island labels shuffled within species: each species keeps its own mix of islands.
        labels = ["Maui", "Hawaii", "Maui", "Kauai", "Kauai", "Kauai"]
        blocks = ["APAP", "APAP", "APAP", "AKIK", "AKIK", "AKIK"]
        generator = random.Random(1)
        for k in range(20):
            shuffled = compare_birds.shuffle_within(labels, blocks, generator)
            self.assertEqual(sorted(shuffled[:3]), ["Hawaii", "Maui", "Maui"])
            self.assertEqual(shuffled[3:], ["Kauai", "Kauai", "Kauai"])
        # Only the 3 ʻApapane can trade labels; the ʻAkikiki all share one island.
        self.assertEqual(compare_birds.birds_that_can_move(labels, blocks), 3)


class CompareToPaperTests(unittest.TestCase):

    def test_bird_share_and_read_share(self):
        # bird1: 30 moth reads + 70 spider reads. bird2: 100 spider reads.
        target = {"a1": {"order": "Lepidoptera"}, "a2": {"order": "Araneae"}}
        counts = {"bird1": {"a1": 30, "a2": 70}, "bird2": {"a2": 100}}
        # 1 of 2 birds has moths = 50%
        self.assertEqual(compare_to_paper.percent_of_birds(target, counts, "order", "Lepidoptera"), 50)
        # mean of 30% and 0% = 15%
        self.assertEqual(compare_to_paper.mean_percent_reads(target, counts, "order", "Lepidoptera"), 15)


if __name__ == "__main__":
    unittest.main()
