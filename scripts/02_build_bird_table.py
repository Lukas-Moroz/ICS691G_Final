# Step 02. Build the bird and sequencing run tables
# Reads BioSample XML, the ENA run table, and config/study_species.tsv.
# Writes birds.tsv and runs.tsv under data/processed/.

import xml.etree.ElementTree as ElementTree
from pathlib import Path

from tools import read_tsv, write_tsv

PROJECT = Path(__file__).resolve().parent.parent
ISLANDS = {"USA:Hawaii Island": "Hawaii", "USA:Kauai": "Kauai", "USA:Maui": "Maui", "USA:Oahu": "Oahu"}
BIRD_COLUMNS = ["sample_name", "biosample_accession", "band_number", "collection_date", "species_scientific",
                "species_common", "species_code", "island", "foraging_guild", "native_status",
                "include_in_study", "note"]
RUN_COLUMNS = ["run_accession", "sample_name", "marker", "read_pairs",
               "fastq_1_url", "fastq_2_url", "fastq_1_md5", "fastq_2_md5"]


# Input parsing
def read_biosamples():
    """Read every sample record from the XML files into a list of dictionaries."""
    records = []
    for xml_file in sorted((PROJECT / "data" / "raw" / "biosamples").glob("*.xml")):
        for sample in ElementTree.parse(xml_file).getroot().findall("BioSample"):
            record = {"biosample_accession": sample.get("accession")}
            for identifier in sample.find("Ids").findall("Id"):
                if identifier.get("db_label") == "Sample name":
                    record["sample_name"] = identifier.text
            for attribute in sample.find("Attributes").findall("Attribute"):
                record[attribute.get("attribute_name")] = attribute.text
            records.append(record)
    return records


# Cohort selection
def make_birds(records, species_by_host):
    """One row per sample, plus the include_in_study decision."""
    birds = []
    for record in records:
        species = species_by_host[record["host"]]
        name = record["sample_name"]
        parts = name.split("-")
        birds.append({
            "sample_name": name,
            "biosample_accession": record["biosample_accession"],
            "band_number": parts[0] + "-" + parts[1],
            "collection_date": record["collection_date"],
            "species_scientific": species["species_scientific"],
            "species_common": species["species_common"],
            "species_code": species["species_code"],
            "island": ISLANDS[record["geo_loc_name"]],
            "foraging_guild": species["foraging_guild"],
            "native_status": species["native_status"],
            "include_in_study": species["in_study"],
            "note": "",
        })

    # Sort by date so the first sample of each band is the earliest one.
    birds.sort(key=date_then_name)
    bands_seen = set()
    for bird in birds:
        if bird["include_in_study"] == "no":
            bird["note"] = "not a study species"
        elif bird["band_number"] in bands_seen:
            bird["include_in_study"] = "no"
            bird["note"] = "recapture"
        else:
            bands_seen.add(bird["band_number"])
    birds.sort(key=sample_name)
    return birds


def date_then_name(bird):
    return (bird["collection_date"], bird["sample_name"])


def sample_name(row):
    return row["sample_name"]


def make_runs(birds):
    """One row per sequencing run. ENA lists the two FASTQ files in one column, split by ';'."""
    name_by_accession = {}
    for bird in birds:
        name_by_accession[bird["biosample_accession"]] = bird["sample_name"]
    runs = []
    for row in read_tsv(PROJECT / "data" / "raw" / "ena_runs.tsv"):
        urls = row["fastq_ftp"].split(";")
        md5s = row["fastq_md5"].split(";")
        runs.append({
            "run_accession": row["run_accession"],
            "sample_name": name_by_accession[row["sample_accession"]],
            "marker": row["library_name"].split("_")[0],  # "COI_12" -> "COI"
            "read_pairs": row["read_count"],
            "fastq_1_url": "https://" + urls[0], "fastq_2_url": "https://" + urls[1],
            "fastq_1_md5": md5s[0], "fastq_2_md5": md5s[1],
        })
    runs.sort(key=sample_name)
    return runs


# Workflow
def main():
    # 1. Load the species and guild definitions from the paper.
    species_by_host = {}
    for species in read_tsv(PROJECT / "config" / "study_species.tsv"):
        species_by_host[species["ncbi_host_name"]] = species

    # 2. Select study birds and link sequencing runs by accession.
    birds = make_birds(read_biosamples(), species_by_host)
    runs = make_runs(birds)

    # 3. Save both tables.
    write_tsv(PROJECT / "data" / "processed" / "birds.tsv", BIRD_COLUMNS, birds)
    write_tsv(PROJECT / "data" / "processed" / "runs.tsv", RUN_COLUMNS, runs)

    included = 0
    for bird in birds:
        if bird["include_in_study"] == "yes":
            included = included + 1
    print(str(len(birds)) + " samples, " + str(included) + " in the study; " + str(len(runs)) + " runs")


if __name__ == "__main__":
    main()
