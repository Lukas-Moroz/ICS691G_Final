"""
test_demo_steps.py — Tests for the Week 12-13 scripts that do not need real data:
    08_run_parameter_tuning.py   ranking of scoring settings
    09_make_demo_set.py          choosing the demo birds and their ASVs
    11_link_results_to_birds.py  joining birds + ASV counts + classifications
    12_checkpoint_demo.py        the readable report

The classifier itself is Codex's (src/classify_asvs.py), so these tests feed small
hand-made tables to the functions. Every expected value is worked out by hand in the
comment next to it.

Run all tests from the project folder:
    .venv/bin/python -m unittest discover -s tests -v
"""

import unittest

from script_loader import load_script

tuning = load_script("08_run_parameter_tuning.py")
demo_set = load_script("09_make_demo_set.py")
linking = load_script("11_link_results_to_birds.py")
report = load_script("12_checkpoint_demo.py")

RANKS = ["kingdom", "phylum", "class", "order", "family", "genus", "species"]


def make_bird(sample_name, species_code, island, include="yes"):
    """A minimal birds.tsv row for the tests."""
    return {"sample_name": sample_name, "species_code": species_code, "island": island,
            "include_in_study": include, "species_common": "name of " + species_code,
            "foraging_guild": "Omnivore", "native_status": "native"}


def make_classification(asv_id, names, identity="97.5"):
    """A minimal classifications.tsv row: names is a list of 7 rank names ('' = unknown)."""
    row = {"asv_id": asv_id, "best_ref_id": "REF_" + asv_id, "percent_identity": identity,
           "query_coverage": "100.0", "lowest_rank": "family"}
    for position in range(7):
        row[RANKS[position]] = names[position]
    return row


class TestParameterRanking(unittest.TestCase):

    def test_genus_accuracy_first_then_fewest_wrong(self):
        rows = [
            {"match": "1", "mismatch": "-1", "gap": "-2", "rank": "genus", "queries": "50",
             "correct": "40", "wrong": "6", "unassigned": "4", "percent_correct": "80.0"},
            {"match": "2", "mismatch": "-3", "gap": "-5", "rank": "genus", "queries": "50",
             "correct": "42", "wrong": "2", "unassigned": "6", "percent_correct": "84.0"},
            {"match": "1", "mismatch": "-3", "gap": "-5", "rank": "genus", "queries": "50",
             "correct": "42", "wrong": "1", "unassigned": "7", "percent_correct": "84.0"},
            {"match": "5", "mismatch": "-4", "gap": "-8", "rank": "family", "queries": "50",
             "correct": "49", "wrong": "0", "unassigned": "1", "percent_correct": "98.0"},
        ]
        ranked = tuning.rank_settings(rows)
        # Only the 3 genus rows count. 84% beats 80%. The two 84% settings tie, and
        # (1,-3,-5) has 1 wrong call vs 2, so it comes first.
        order = []
        for setting in ranked:
            order.append((setting["match"], setting["mismatch"], setting["gap"]))
        self.assertEqual(order, [("1", "-3", "-5"), ("2", "-3", "-5"), ("1", "-1", "-2")])

    def test_ranking_text_names_the_winner(self):
        rows = [{"match": "2", "mismatch": "-3", "gap": "-5", "rank": "genus", "queries": "5",
                 "correct": "4", "wrong": "1", "unassigned": "0", "percent_correct": "80.0"}]
        lines = tuning.format_ranking("COI", tuning.rank_settings(rows))
        self.assertIn("Suggested for config/scoring.tsv: match 2, mismatch -3, gap -5", lines[-1])


class TestChoosingDemoBirds(unittest.TestCase):

    def test_most_reads_wins_and_rules_are_followed(self):
        birds = [
            make_bird("a1", "APAP", "Kauai"),
            make_bird("a2", "APAP", "Kauai"),
            make_bird("a3", "APAP", "Kauai", include="no"),   # a recapture: never chosen
            make_bird("w1", "WAWE", "Kauai"),                 # has no 16S reads: not eligible
            make_bird("w2", "WAWE", "Kauai"),
        ]
        totals = {"COI": {"a1": 100, "a2": 300, "a3": 999, "w1": 500, "w2": 50},
                  "16S": {"a1": 1000, "a2": 100, "a3": 999, "w2": 10}}
        chosen = demo_set.choose_demo_birds(birds, totals)
        # a1: 100 + 1000 = 1100 beats a2: 300 + 100 = 400. a3 is excluded.
        # w1 lacks 16S, so w2 (50 + 10 = 60) is the only White-eye. Maui and Hawaii: none.
        names = []
        for bird in chosen:
            names.append(bird["sample_name"])
        self.assertEqual(names, ["a1", "w2"])

    def test_tie_goes_to_the_first_bird(self):
        birds = [make_bird("b1", "APAP", "Maui"), make_bird("b2", "APAP", "Maui")]
        totals = {"COI": {"b1": 70, "b2": 70}}
        chosen = demo_set.choose_demo_birds(birds, totals)
        self.assertEqual(chosen[0]["sample_name"], "b1")

    def test_top_asvs_for_bird(self):
        counts = [
            {"sample_name": "a1", "asv_id": "ASV3", "reads": "50"},
            {"sample_name": "a1", "asv_id": "ASV1", "reads": "50"},
            {"sample_name": "a1", "asv_id": "ASV2", "reads": "10"},
            {"sample_name": "zz", "asv_id": "ASV9", "reads": "999"},
        ]
        # ASV1 and ASV3 tie at 50 reads; the tie goes to the alphabetically first ID.
        self.assertEqual(demo_set.top_asvs_for_bird(counts, "a1", 2), ["ASV1", "ASV3"])

    def test_total_reads_per_sample(self):
        counts = [{"sample_name": "a1", "asv_id": "X", "reads": "5"},
                  {"sample_name": "a1", "asv_id": "Y", "reads": "7"},
                  {"sample_name": "b1", "asv_id": "X", "reads": "1"}]
        self.assertEqual(demo_set.total_reads_per_sample(counts), {"a1": 12, "b1": 1})


class TestLinkingResultsToBirds(unittest.TestCase):

    def setUp(self):
        self.birds = [{"sample_name": "a1", "species_common": "ʻApapane", "species_code": "APAP",
                       "island": "Kauai", "foraging_guild": "Nectarivore", "native_status": "native"}]
        self.counts = {"COI": [
            {"sample_name": "a1", "asv_id": "COI_ASV0001", "reads": "30"},
            {"sample_name": "a1", "asv_id": "COI_ASV0002", "reads": "10"},
            {"sample_name": "a1", "asv_id": "COI_ASV0003", "reads": "60"},   # not classified
            {"sample_name": "w2", "asv_id": "COI_ASV0001", "reads": "5"},    # not a demo bird
        ]}
        self.classifications = {"COI": [
            make_classification("COI_ASV0001", ["Animalia", "Arthropoda", "Insecta", "Diptera",
                                                "Drosophilidae", "", ""]),
            make_classification("COI_ASV0002", ["", "", "", "", "", "", ""], identity="70.0"),
        ]}

    def test_one_row_per_classified_asv_with_percentages(self):
        linked = linking.link_rows(self.birds, self.counts, self.classifications)
        # Bird a1 has 30 + 10 + 60 = 100 COI reads in total, so ASV0001 is 30.0% and
        # ASV0002 is 10.0%. ASV0003 was not classified, so it gets no row.
        self.assertEqual(len(linked), 2)
        self.assertEqual(linked[0]["asv_id"], "COI_ASV0001")
        self.assertEqual(linked[0]["percent_of_bird_reads"], 30.0)
        self.assertEqual(linked[0]["family"], "Drosophilidae")
        self.assertEqual(linked[0]["island"], "Kauai")
        self.assertEqual(linked[1]["asv_id"], "COI_ASV0002")
        self.assertEqual(linked[1]["percent_of_bird_reads"], 10.0)

    def test_every_output_column_is_filled_in(self):
        linked = linking.link_rows(self.birds, self.counts, self.classifications)
        for row in linked:
            self.assertEqual(sorted(row.keys()), sorted(linking.LINKED_COLUMNS))


class TestReport(unittest.TestCase):

    def test_taxonomy_label(self):
        row = make_classification("X", ["Animalia", "Arthropoda", "Insecta", "Diptera", "Drosophilidae", "", ""])
        # The lowest three named ranks: Insecta, Diptera, Drosophilidae.
        self.assertEqual(report.taxonomy_label(row), "Insecta > Diptera > Drosophilidae")
        blank = make_classification("Y", ["", "", "", "", "", "", ""])
        self.assertEqual(report.taxonomy_label(blank), "unassigned")

    def test_ohia_check(self):
        ohia = make_classification("P", ["Viridiplantae", "Streptophyta", "Magnoliopsida", "Myrtales",
                                         "Myrtaceae", "Metrosideros", ""])
        ohia["marker"] = "ITS2"
        grass = make_classification("Q", ["Viridiplantae", "Streptophyta", "Magnoliopsida", "Poales",
                                          "Poaceae", "Poa", ""])
        grass["marker"] = "ITS2"
        insect = make_classification("R", ["Animalia", "Arthropoda", "Insecta", "", "", "", ""])
        insect["marker"] = "COI"
        self.assertEqual(report.ohia_check([grass, ohia]), "yes")
        self.assertEqual(report.ohia_check([grass]), "no")
        self.assertEqual(report.ohia_check([insect]), "ITS2 not classified")

    def test_report_block_for_a_bird(self):
        linking_test = TestLinkingResultsToBirds()
        linking_test.setUp()
        linked = linking.link_rows(linking_test.birds, linking_test.counts, linking_test.classifications)
        for row in linked:
            row["reads"] = str(row["reads"])
            row["percent_of_bird_reads"] = str(row["percent_of_bird_reads"])
        lines = report.format_report(linked)
        text = "\n".join(lines)
        self.assertIn("=== ʻApapane (APAP) · Kauaʻi · Nectarivore · native · sample a1 ===", text)
        self.assertIn("COI_ASV0001  Insecta > Diptera > Drosophilidae  [97.5% identity]", text)
        self.assertIn("ʻōhiʻa (Metrosideros) in the plant DNA? ITS2 not classified", text)


if __name__ == "__main__":
    unittest.main()
