"""
test_bird_table.py — Tests for scripts/02_build_bird_table.py (the sample-label repair).

Most tests use a tiny FAKE BioSample file, tests/fixtures_data/biosamples_small.xml,
which has the same problem as the real data: the extra columns of records 1 and 2 are
swapped. Every expected value below was worked out by hand from that file; the comment
next to each check explains how.

Run all tests from the project folder:
    .venv/bin/python -m unittest discover -s tests -v
"""

import unittest
from pathlib import Path

from script_loader import load_script

bird_table = load_script("02_build_bird_table.py")

FIXTURES_FOLDER = Path(__file__).resolve().parent / "fixtures_data"
CONFIG_FOLDER = Path(__file__).resolve().parent.parent / "config"


def load_species_lookups():
    """Read config/study_species.tsv into the two lookup tables the script uses."""
    species_by_host_name = {}
    species_by_column_name = {}
    for species in bird_table.read_tsv(CONFIG_FOLDER / "study_species.tsv"):
        species_by_host_name[species["ncbi_host_name"]] = species
        if species["ncbi_species_column_name"] != "":
            species_by_column_name[species["ncbi_species_column_name"]] = species
    return species_by_host_name, species_by_column_name


def build_fake_birds():
    """Run the repair on the fake file and return (records, birds), with include_in_study filled in."""
    records = bird_table.read_biosample_file(FIXTURES_FOLDER / "biosamples_small.xml")
    species_by_host_name, species_by_column_name = load_species_lookups()
    tally, disagreements, unmatched_names = bird_table.cross_check_with_extra_columns(records, species_by_column_name)
    birds = bird_table.build_bird_rows(records, species_by_host_name, unmatched_names)
    bird_table.choose_samples_for_study(birds, species_by_host_name)
    return records, birds


class TestSmallHelpers(unittest.TestCase):

    def test_island_from_geo_location(self):
        self.assertEqual(bird_table.island_from_geo_location("USA:Hawaii Island"), "Hawaii")
        self.assertEqual(bird_table.island_from_geo_location("USA:Oahu"), "Oahu")

    def test_unknown_location_stops_with_an_error(self):
        with self.assertRaises(ValueError):
            bird_table.island_from_geo_location("USA:Lanai")

    def test_island_from_extra_column(self):
        self.assertEqual(bird_table.island_from_extra_column("Big Island"), "Hawaii")
        self.assertEqual(bird_table.island_from_extra_column(None), "")
        self.assertEqual(bird_table.island_from_extra_column("Additional"), "")

    def test_date_from_extra_column(self):
        # 2/23/19 means month 2, day 23, year 2019.
        self.assertEqual(bird_table.date_from_extra_column("2/23/19"), "2019-02-23")
        self.assertEqual(bird_table.date_from_extra_column(None), "")
        self.assertEqual(bird_table.date_from_extra_column("not a date"), "")

    def test_band_from_sample_name(self):
        self.assertEqual(bird_table.band_from_sample_name("1711-72698-032616-16S"), "1711-72698")
        self.assertEqual(bird_table.band_from_sample_name("1490-89708-16S"), "1490-89708")

    def test_compare_values(self):
        self.assertEqual(bird_table.compare_values("Maui", "Maui"), "agree")
        self.assertEqual(bird_table.compare_values("Maui", "Kauai"), "disagree")
        self.assertEqual(bird_table.compare_values("Maui", ""), "missing")
        self.assertEqual(bird_table.compare_values(None, "Maui"), "missing")


class TestRepairOnFakeData(unittest.TestCase):

    def setUp(self):
        self.records = bird_table.read_biosample_file(FIXTURES_FOLDER / "biosamples_small.xml")
        self.species_by_host_name, self.species_by_column_name = load_species_lookups()

    def test_reads_every_record(self):
        names = []
        for record in self.records:
            names.append(record["sample_name"])
        self.assertEqual(names, ["1000-00001-16S", "1000-00002-16S", "1000-00001-080119-16S", "1000-00004-16S"])

    def test_the_shift_is_visible_inside_each_record(self):
        # Record 1: host ʻApapane, extra column says White-eye   -> no
        # Record 2: host White-eye, extra column says ʻApapane   -> no
        # Record 3: host ʻApapane, extra column says ʻApapane    -> yes
        # Record 4: host Puaiohi, no extra species at all       -> no
        # So exactly 1 record agrees with itself.
        agreements = bird_table.count_agreement_within_same_record(self.records, self.species_by_column_name)
        self.assertEqual(agreements, 1)

    def test_matching_by_sample_id_repairs_the_shift(self):
        # Record 1's name (1000-00001-16S) is the sample_id in record 2's extra columns:
        #   ʻApapane, Maui, 5/1/19 -> matches record 1's host, island and date.
        # Record 2's name is the sample_id in record 1's extra columns:
        #   White-eye, Kauai, 6/2/19 -> matches record 2.
        # Record 3 matches its own extra columns. Record 4's name is nobody's sample_id.
        tally, disagreements, unmatched_names = bird_table.cross_check_with_extra_columns(
            self.records, self.species_by_column_name)
        self.assertEqual(tally["species"], {"agree": 3, "disagree": 0, "missing": 0})
        self.assertEqual(tally["island"], {"agree": 3, "disagree": 0, "missing": 0})
        self.assertEqual(tally["date"], {"agree": 3, "disagree": 0, "missing": 0})
        self.assertEqual(disagreements, [])
        self.assertEqual(unmatched_names, ["1000-00004-16S"])

    def test_bird_rows_use_group_a_and_the_species_table(self):
        records, birds = build_fake_birds()
        bird_by_name = {}
        for bird in birds:
            bird_by_name[bird["sample_name"]] = bird

        # Record 1: group A says ʻApapane on Maui. Guild and status come from config (Table 1).
        first = bird_by_name["1000-00001-16S"]
        self.assertEqual(first["species_code"], "APAP")
        self.assertEqual(first["island"], "Maui")
        self.assertEqual(first["foraging_guild"], "Nectarivore")
        self.assertEqual(first["native_status"], "native")
        self.assertEqual(first["band_number"], "1000-00001")
        self.assertEqual(first["include_in_study"], "yes")

        # Record 2: group A says Warbling White-eye on Kauai, an introduced species.
        second = bird_by_name["1000-00002-16S"]
        self.assertEqual(second["species_code"], "WAWE")
        self.assertEqual(second["island"], "Kauai")
        self.assertEqual(second["native_status"], "introduced")
        self.assertEqual(second["include_in_study"], "yes")

    def test_recapture_keeps_the_earliest_sample(self):
        # Records 1 and 3 share band 1000-00001. Record 1 is from 2019-05-01, record 3 from
        # 2019-08-01, so record 1 is kept and record 3 is left out.
        records, birds = build_fake_birds()
        for bird in birds:
            if bird["sample_name"] == "1000-00001-080119-16S":
                self.assertEqual(bird["include_in_study"], "no")
                self.assertIn("recapture", bird["note"])
                self.assertIn("1000-00001-16S", bird["note"])

    def test_species_outside_the_study_is_left_out(self):
        # Record 4 is a Puaiohi (in_study = no in config) and could not be cross-checked.
        records, birds = build_fake_birds()
        for bird in birds:
            if bird["sample_name"] == "1000-00004-16S":
                self.assertEqual(bird["include_in_study"], "no")
                self.assertIn("not one of the 16 study species", bird["note"])
                self.assertIn("not cross-checked", bird["note"])

    def test_run_rows(self):
        records, birds = build_fake_birds()
        run_table_rows = bird_table.read_tsv(FIXTURES_FOLDER / "ena_runs_small.tsv")
        runs = bird_table.build_run_rows(run_table_rows, birds)

        # The file lists the 16S run first, but runs.tsv puts COI before 16S.
        self.assertEqual(runs[0]["run_accession"], "SRRTEST1")
        self.assertEqual(runs[0]["marker"], "COI")
        self.assertEqual(runs[0]["sample_name"], "1000-00001-16S")
        self.assertEqual(runs[0]["fastq_1_url"], "https://ftp.example.org/SRRTEST1_1.fastq.gz")
        self.assertEqual(runs[0]["fastq_2_url"], "https://ftp.example.org/SRRTEST1_2.fastq.gz")
        self.assertEqual(runs[0]["fastq_1_bytes"], "10")
        self.assertEqual(runs[0]["fastq_2_md5"], "bbb")
        self.assertEqual(runs[1]["marker"], "16S")
        self.assertEqual(runs[1]["sample_name"], "1000-00002-16S")

    def test_fastq_files_in_the_wrong_order_stop_with_an_error(self):
        records, birds = build_fake_birds()
        row = {
            "run_accession": "SRRBAD", "sample_accession": "SAMNTEST1", "library_name": "COI_9",
            "read_count": "5", "fastq_ftp": "x/SRRBAD_2.fastq.gz;x/SRRBAD_1.fastq.gz",
            "fastq_bytes": "1;2", "fastq_md5": "a;b",
        }
        with self.assertRaises(ValueError):
            bird_table.build_run_rows([row], birds)


class TestConfigTables(unittest.TestCase):

    def test_sixteen_study_species_two_introduced(self):
        # The paper studies 16 species: 14 honeycreepers plus 2 introduced songbirds.
        study_codes = []
        introduced_codes = []
        for species in bird_table.read_tsv(CONFIG_FOLDER / "study_species.tsv"):
            if species["in_study"] == "yes":
                study_codes.append(species["species_code"])
                if species["native_status"] == "introduced":
                    introduced_codes.append(species["species_code"])
        self.assertEqual(len(study_codes), 16)
        self.assertEqual(sorted(introduced_codes), ["HOFI", "WAWE"])

    def test_paper_table_one_adds_up_to_356(self):
        # By hand from Table 1: 8+20+17+20+20+27+60+40+17+5+8+40+5+20+9+40 = 356
        total = 0
        for row in bird_table.read_tsv(CONFIG_FOLDER / "paper_table1_counts.tsv"):
            total = total + int(row["paper_count"])
        self.assertEqual(total, 356)


if __name__ == "__main__":
    unittest.main()
