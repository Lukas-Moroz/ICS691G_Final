"""
02_build_bird_table.py — Repair the sample labels and build one clean table of birds.

WHAT THIS SCRIPT DOES
    It reads the files downloaded by 01_download_run_tables.py and writes:
      data/processed/birds.tsv     one row per bird sample: species, island, feeding guild,
                                   native/introduced, and whether it is used in the study
      data/processed/runs.tsv      one row per sequencing run, linked to its bird sample
      results/metadata_checks.txt  the evidence for the repair, plus a comparison with
                                   Table 1 of Costantini et al. (2024)

THE PROBLEM THIS SCRIPT FIXES
    Every NCBI BioSample record has two groups of columns:
      Group A, standard NCBI columns: the sample name, host, geo_loc_name (island) and
               collection_date.
      Group B, extra columns the authors added: sample_id, species, island, band_number,
               foraging_guild, date_collected, and a few more.
    In almost every record, group B describes a DIFFERENT bird than group A. For example,
    the record named 1490-89708-16S says host = Chlorodrepanis virens (Hawaiʻi ʻAmakihi)
    on Hawaiʻi Island, but its group B says sample_id = 2280-37784-16S, a Warbling
    White-eye from Kauaʻi. It looks like the extra columns were pasted in a different
    row order.

    Evidence that group A is right: if we look up each group B row by its OWN sample_id,
    it agrees with group A for almost every bird (species, island and date). This script
    recomputes those numbers every time and writes them to results/metadata_checks.txt.

    So this script:
      * trusts group A (sample name, host, island, date). The sequencing runs are linked
        to group A's sample name too.
      * takes the feeding guild and native/introduced status from the paper's Table 1
        (config/study_species.tsv), not from group B.
      * uses group B ONLY as a double-check.

OTHER RULES
    * Recaptures: some birds were sampled twice. A sample name starts with the bird's band
      number (1711-72698-032616-16S -> band 1711-72698). Like the paper, we use one sample
      per bird: the earliest one. The others get include_in_study = no.
    * Species that are not part of the study (Kauaʻi ʻElepaio, Puaiohi) get
      include_in_study = no.
    * A sample whose name has no matching group B row cannot be double-checked. It is
      kept, and its note says so.

HOW TO RUN IT (from the project folder)
    .venv/bin/python scripts/02_build_bird_table.py
    It runs in about a second, so the smoke test is simply running it.
"""

import csv
import xml.etree.ElementTree as ElementTree
from datetime import datetime
from pathlib import Path

# ----------------------------------------------------------------------------------
# Files this script reads and writes
# ----------------------------------------------------------------------------------
PROJECT_FOLDER = Path(__file__).resolve().parent.parent
BIOSAMPLE_FOLDER = PROJECT_FOLDER / "data" / "raw" / "biosamples"
RUN_TABLE_FILE = PROJECT_FOLDER / "data" / "raw" / "ena_runs.tsv"
STUDY_SPECIES_FILE = PROJECT_FOLDER / "config" / "study_species.tsv"
PAPER_COUNTS_FILE = PROJECT_FOLDER / "config" / "paper_table1_counts.tsv"
BIRDS_FILE = PROJECT_FOLDER / "data" / "processed" / "birds.tsv"
RUNS_FILE = PROJECT_FOLDER / "data" / "processed" / "runs.tsv"
CHECKS_FILE = PROJECT_FOLDER / "results" / "metadata_checks.txt"

# Column order of the two output tables (see docs/contract.md).
BIRD_COLUMNS = [
    "sample_name", "biosample_accession", "band_number", "collection_date",
    "species_scientific", "species_common", "species_code", "island",
    "foraging_guild", "native_status", "include_in_study", "note",
]
RUN_COLUMNS = [
    "run_accession", "sample_name", "biosample_accession", "marker", "read_pairs",
    "fastq_1_url", "fastq_2_url", "fastq_1_bytes", "fastq_2_bytes", "fastq_1_md5", "fastq_2_md5",
]
MARKERS = ["COI", "ITS2", "16S"]

# How each data source writes island names, translated to our spelling.
ISLAND_FROM_GEO_LOCATION = {          # group A, column geo_loc_name
    "USA:Hawaii Island": "Hawaii",
    "USA:Kauai": "Kauai",
    "USA:Maui": "Maui",
    "USA:Oahu": "Oahu",
}
ISLAND_FROM_EXTRA_COLUMN = {          # group B, column island
    "Big Island": "Hawaii",
    "Kauai": "Kauai",
    "Maui": "Maui",
    "Oahu": "Oahu",
}


# ==================================================================================
# Reading and writing tables
# ==================================================================================
def read_tsv(path):
    """Read a tab-separated table into a list of dictionaries (one per row, keyed by the header)."""
    rows = []
    with open(path, encoding="utf-8", newline="") as table:
        reader = csv.DictReader(table, delimiter="\t")
        for row in reader:
            rows.append(row)
    return rows


def write_tsv(path, columns, rows):
    """Write a list of dictionaries as a tab-separated table with the given column order."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as table:
        writer = csv.DictWriter(table, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def read_biosample_file(xml_file):
    """
    Read one BioSample XML file downloaded from NCBI.

    Output: a list of records. Each record is a dictionary such as
        {"biosample_accession": "SAMN42468798", "sample_name": "1490-89708-16S",
         "host": "Chlorodrepanis virens", "geo_loc_name": "USA:Hawaii Island", ...}
    Every <Attribute> in the XML becomes one entry, named by its attribute_name.
    """
    records = []
    tree = ElementTree.parse(xml_file)
    for biosample in tree.getroot().findall("BioSample"):
        record = {"biosample_accession": biosample.get("accession")}
        for identifier in biosample.find("Ids").findall("Id"):
            if identifier.get("db_label") == "Sample name":
                record["sample_name"] = identifier.text
        for attribute in biosample.find("Attributes").findall("Attribute"):
            record[attribute.get("attribute_name")] = attribute.text
        records.append(record)
    return records


def read_all_biosamples(folder):
    """Read every BioSample XML file in a folder and return all records in one list."""
    all_records = []
    for xml_file in sorted(folder.glob("*.xml")):
        all_records.extend(read_biosample_file(xml_file))
    return all_records


# ==================================================================================
# Small translation helpers
# ==================================================================================
def island_from_geo_location(geo_location):
    """
    Translate group A's location text into an island name: "USA:Hawaii Island" -> "Hawaii".
    An unknown location stops the script with an error, so a surprise is never mislabeled.
    """
    if geo_location not in ISLAND_FROM_GEO_LOCATION:
        raise ValueError("Unknown geo_loc_name: " + str(geo_location))
    return ISLAND_FROM_GEO_LOCATION[geo_location]


def island_from_extra_column(island_text):
    """Translate group B's island text ("Big Island", "Kauai", ...) into an island name, or "" if unknown."""
    if island_text in ISLAND_FROM_EXTRA_COLUMN:
        return ISLAND_FROM_EXTRA_COLUMN[island_text]
    return ""


def date_from_extra_column(date_text):
    """
    Group B writes dates as month/day/two-digit-year, for example "2/23/19".
    Return the same date written like group A ("2019-02-23"), or "" if it is missing or unreadable.
    """
    if date_text is None:
        return ""
    try:
        parsed = datetime.strptime(date_text, "%m/%d/%y")
    except ValueError:
        return ""
    return parsed.strftime("%Y-%m-%d")


def band_from_sample_name(sample_name):
    """The first two dash-separated parts of a sample name are the band number: "1711-72698-032616-16S" -> "1711-72698"."""
    parts = sample_name.split("-")
    return parts[0] + "-" + parts[1]


def compare_values(value_a, value_b):
    """Compare two values: "missing" if either is empty, else "agree" or "disagree"."""
    if value_a in (None, "") or value_b in (None, ""):
        return "missing"
    if value_a == value_b:
        return "agree"
    return "disagree"


# ==================================================================================
# The double-check: group A against group B
# ==================================================================================
def host_name_from_extra_species(extra_species, species_by_column_name):
    """Translate group B's common name ("Apapane") into group A's scientific host name, or "" if unknown."""
    if extra_species in species_by_column_name:
        return species_by_column_name[extra_species]["ncbi_host_name"]
    return ""


def count_agreement_within_same_record(records, species_by_column_name):
    """
    How often do group A's host and group B's species agree INSIDE the same record?
    This number shows the shift: if the columns were in the right rows, it would be
    close to the total.
    """
    agreements = 0
    for record in records:
        extra_host = host_name_from_extra_species(record.get("species"), species_by_column_name)
        if extra_host == record["host"]:
            agreements = agreements + 1
    return agreements


def cross_check_with_extra_columns(records, species_by_column_name):
    """
    For each record, find the group B row whose sample_id equals this record's sample
    name, then compare species, island and date with group A.

    Output: (tally, disagreements, unmatched_names)
      tally            e.g. {"species": {"agree": 371, "disagree": 0, "missing": 1}, ...}
      disagreements    text lines describing each disagreement or missing value
      unmatched_names  sample names that have no group B row at all
    """
    record_by_sample_id = {}
    for record in records:
        record_by_sample_id[record.get("sample_id")] = record

    tally = {}
    for field in ["species", "island", "date"]:
        tally[field] = {"agree": 0, "disagree": 0, "missing": 0}
    disagreements = []
    unmatched_names = []

    for record in records:
        name = record["sample_name"]
        if name not in record_by_sample_id:
            unmatched_names.append(name)
            continue
        extra = record_by_sample_id[name]

        results = {
            "species": compare_values(record["host"],
                                      host_name_from_extra_species(extra.get("species"), species_by_column_name)),
            "island": compare_values(island_from_geo_location(record["geo_loc_name"]),
                                     island_from_extra_column(extra.get("island"))),
            "date": compare_values(record["collection_date"], date_from_extra_column(extra.get("date_collected"))),
        }
        for field in results:
            outcome = results[field]
            tally[field][outcome] = tally[field][outcome] + 1
            if outcome != "agree":
                disagreements.append(name + ": " + field + " " + outcome
                                     + " (group A host " + str(record["host"]) + ", "
                                     + str(record["geo_loc_name"]) + ", " + str(record["collection_date"])
                                     + " | group B " + str(extra.get("species")) + ", "
                                     + str(extra.get("island")) + ", " + str(extra.get("date_collected")) + ")")
    return tally, disagreements, unmatched_names


# ==================================================================================
# Building the two output tables
# ==================================================================================
def build_bird_rows(records, species_by_host_name, unmatched_names):
    """
    Make one birds.tsv row per BioSample record, using group A plus the species table.
    include_in_study is filled in later by choose_samples_for_study().
    """
    birds = []
    for record in records:
        host = record["host"]
        if host not in species_by_host_name:
            raise ValueError("Host species missing from config/study_species.tsv: " + str(host))
        species = species_by_host_name[host]

        note = ""
        if record["sample_name"] in unmatched_names:
            note = "not cross-checked (no group B row has this sample_id)"

        birds.append({
            "sample_name": record["sample_name"],
            "biosample_accession": record["biosample_accession"],
            "band_number": band_from_sample_name(record["sample_name"]),
            "collection_date": record["collection_date"],
            "species_scientific": species["species_scientific"],
            "species_common": species["species_common"],
            "species_code": species["species_code"],
            "island": island_from_geo_location(record["geo_loc_name"]),
            "foraging_guild": species["foraging_guild"],
            "native_status": species["native_status"],
            "include_in_study": "",
            "note": note,
        })
    return birds


def earliest_date_first(bird):
    """Sorting rule for recaptures: earliest collection date first; if two dates tie, alphabetical sample name."""
    return (bird["collection_date"], bird["sample_name"])


def by_sample_name(bird):
    """Sorting rule for birds.tsv: alphabetical by sample name."""
    return bird["sample_name"]


def by_marker_then_sample(run_row):
    """Sorting rule for runs.tsv: all COI runs, then ITS2, then 16S; alphabetical by sample within each."""
    return (MARKERS.index(run_row["marker"]), run_row["sample_name"])


def add_note(bird, text):
    """Add a sentence to a bird's note column, keeping any note it already has."""
    if bird["note"] == "":
        bird["note"] = text
    else:
        bird["note"] = bird["note"] + "; " + text


def choose_samples_for_study(birds, species_by_host_name):
    """
    Fill in include_in_study ("yes"/"no") for every bird, following these rules in order:
      1. The species is not one of the 16 study species -> "no".
      2. Recaptures: among samples with the same band number, keep the earliest
         collection date (if two dates tie, keep the alphabetically first sample name).
         The others -> "no".
      3. Everything else -> "yes".
    """
    in_study_by_code = {}
    for species in species_by_host_name.values():
        in_study_by_code[species["species_code"]] = species["in_study"]

    # Group the study-species samples by band number.
    samples_by_band = {}
    for bird in birds:
        if in_study_by_code[bird["species_code"]] != "yes":
            bird["include_in_study"] = "no"
            add_note(bird, "not one of the 16 study species")
            continue
        band = bird["band_number"]
        if band not in samples_by_band:
            samples_by_band[band] = []
        samples_by_band[band].append(bird)

    for band in samples_by_band:
        samples = samples_by_band[band]
        samples.sort(key=earliest_date_first)
        first_sample = samples[0]
        first_sample["include_in_study"] = "yes"
        for later_sample in samples[1:]:
            later_sample["include_in_study"] = "no"
            add_note(later_sample, "recapture; the earlier sample " + first_sample["sample_name"] + " is used")


def split_pair(text, run_accession, column):
    """ENA puts the forward (_1) and reverse (_2) file values in one column, separated by ';'. Split them."""
    parts = text.split(";")
    if len(parts) != 2:
        raise ValueError(run_accession + ": expected 2 values in " + column + ", found " + str(len(parts)))
    return parts[0], parts[1]


def build_run_rows(run_table_rows, birds):
    """
    Make one runs.tsv row per sequencing run, with the bird's sample name attached.
    The marker comes from the library name: "COI_12" -> "COI".
    """
    sample_name_by_accession = {}
    for bird in birds:
        sample_name_by_accession[bird["biosample_accession"]] = bird["sample_name"]

    runs = []
    for row in run_table_rows:
        run = row["run_accession"]
        marker = row["library_name"].split("_")[0]
        if marker not in MARKERS:
            raise ValueError(run + ": unknown marker in library name " + row["library_name"])
        url_1, url_2 = split_pair(row["fastq_ftp"], run, "fastq_ftp")
        if not url_1.endswith("_1.fastq.gz") or not url_2.endswith("_2.fastq.gz"):
            raise ValueError(run + ": FASTQ files are not in the expected _1/_2 order")
        bytes_1, bytes_2 = split_pair(row["fastq_bytes"], run, "fastq_bytes")
        md5_1, md5_2 = split_pair(row["fastq_md5"], run, "fastq_md5")

        runs.append({
            "run_accession": run,
            "sample_name": sample_name_by_accession[row["sample_accession"]],
            "biosample_accession": row["sample_accession"],
            "marker": marker,
            "read_pairs": row["read_count"],
            "fastq_1_url": "https://" + url_1,
            "fastq_2_url": "https://" + url_2,
            "fastq_1_bytes": bytes_1,
            "fastq_2_bytes": bytes_2,
            "fastq_1_md5": md5_1,
            "fastq_2_md5": md5_2,
        })
    runs.sort(key=by_marker_then_sample)
    return runs


# ==================================================================================
# The report
# ==================================================================================
def compare_with_paper_table(birds, paper_rows):
    """
    Count the included birds per species and island, and put the counts next to the
    paper's Table 1. Differences are listed, not forced to match.
    Output: a list of text lines.
    """
    our_counts = {}
    for bird in birds:
        if bird["include_in_study"] == "yes":
            key = (bird["species_code"], bird["island"])
            our_counts[key] = our_counts.get(key, 0) + 1

    paper_counts = {}
    for row in paper_rows:
        paper_counts[(row["species_code"], row["island"])] = int(row["paper_count"])

    # Every (species, island) pair that appears in either table.
    all_keys = set(our_counts.keys())
    all_keys.update(paper_counts.keys())
    all_keys = sorted(all_keys)

    lines = ["   code  island   NCBI  paper  difference"]
    our_total = 0
    paper_total = 0
    for key in all_keys:
        ours = our_counts.get(key, 0)
        theirs = paper_counts.get(key, 0)
        our_total = our_total + ours
        paper_total = paper_total + theirs
        lines.append("   " + key[0].ljust(6) + key[1].ljust(8) + str(ours).rjust(5)
                     + str(theirs).rjust(7) + str(ours - theirs).rjust(12))
    lines.append("   total         " + str(our_total).rjust(5) + str(paper_total).rjust(7)
                 + str(our_total - paper_total).rjust(12))
    lines.append("   (The paper's text says 344 birds, although its Table 1 adds up to " + str(paper_total) + ".)")
    return lines


def make_report(records, within_record_agreements, tally, disagreements, unmatched_names, birds, paper_rows):
    """Put all the checks together as the text of results/metadata_checks.txt."""
    lines = []
    lines.append("Metadata checks for BioProject PRJNA1135247 (written by scripts/02_build_bird_table.py)")
    lines.append("")
    lines.append("1. Are the extra columns (group B) in the wrong rows?")
    lines.append("   Inside the SAME record, group B's species matches group A's host in "
                 + str(within_record_agreements) + " of " + str(len(records)) + " records.")
    lines.append("")
    lines.append("2. Group A compared with group B, matched by group B's own sample_id")
    for field in ["species", "island", "date"]:
        counts = tally[field]
        lines.append("   " + field.ljust(8) + str(counts["agree"]) + " agree, " + str(counts["disagree"])
                     + " disagree, " + str(counts["missing"]) + " missing a value")
    lines.append("   Not cross-checked (no group B row with this sample_id): " + str(len(unmatched_names)))
    for name in unmatched_names:
        lines.append("      " + name)
    lines.append("   Every disagreement or missing value:")
    for text in disagreements:
        lines.append("      " + text)
    lines.append("")
    lines.append("3. Samples left out of the study")
    excluded_count = 0
    for bird in birds:
        if bird["include_in_study"] == "no":
            excluded_count = excluded_count + 1
            lines.append("   " + bird["sample_name"] + " (" + bird["species_common"] + "): " + bird["note"])
    lines.append("   Included: " + str(len(birds) - excluded_count) + "   Left out: " + str(excluded_count))
    lines.append("")
    lines.append("4. Included birds per species and island: NCBI data vs Table 1 of the paper")
    lines.extend(compare_with_paper_table(birds, paper_rows))
    return lines


def main():
    records = read_all_biosamples(BIOSAMPLE_FOLDER)
    print("Read " + str(len(records)) + " BioSample records.")

    species_rows = read_tsv(STUDY_SPECIES_FILE)
    species_by_host_name = {}
    species_by_column_name = {}
    for species in species_rows:
        species_by_host_name[species["ncbi_host_name"]] = species
        if species["ncbi_species_column_name"] != "":
            species_by_column_name[species["ncbi_species_column_name"]] = species

    within_record_agreements = count_agreement_within_same_record(records, species_by_column_name)
    tally, disagreements, unmatched_names = cross_check_with_extra_columns(records, species_by_column_name)

    birds = build_bird_rows(records, species_by_host_name, unmatched_names)
    choose_samples_for_study(birds, species_by_host_name)
    birds.sort(key=by_sample_name)
    runs = build_run_rows(read_tsv(RUN_TABLE_FILE), birds)

    write_tsv(BIRDS_FILE, BIRD_COLUMNS, birds)
    write_tsv(RUNS_FILE, RUN_COLUMNS, runs)
    report_lines = make_report(records, within_record_agreements, tally, disagreements,
                               unmatched_names, birds, read_tsv(PAPER_COUNTS_FILE))
    CHECKS_FILE.parent.mkdir(parents=True, exist_ok=True)
    CHECKS_FILE.write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    print("\n".join(report_lines))
    print("")
    print("Wrote " + str(len(birds)) + " birds to " + str(BIRDS_FILE.relative_to(PROJECT_FOLDER)))
    print("Wrote " + str(len(runs)) + " runs to " + str(RUNS_FILE.relative_to(PROJECT_FOLDER)))


if __name__ == "__main__":
    main()
