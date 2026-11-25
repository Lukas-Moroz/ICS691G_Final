"""
01_download_run_tables.py — Download the list of sequencing runs and the sample records.

WHAT THIS SCRIPT DOES
    1. Downloads the "run table" for BioProject PRJNA1135247 from ENA, the European copy
       of NCBI's sequence archive. Each row is one sequencing run: one bird sample
       sequenced for one marker (COI, ITS2 or 16S). The table also gives the links to
       the FASTQ files and their MD5 checksums. A checksum is a fingerprint we use later
       to check that a download is complete and not damaged.
    2. Downloads the BioSample record for every sample from NCBI. A BioSample record
       holds what is known about the sample: the host bird species, the island, the
       collection date, and some extra columns the authors added.

    Nothing is changed or cleaned here. Files are saved exactly as received, in
    data/raw/. Cleaning happens in 02_build_bird_table.py.

WHY TWO SOURCES?
    ENA gives simple direct links to the FASTQ files, with checksums. NCBI's BioSample
    database holds the sample descriptions. Both use the same sample accession numbers
    (they start with "SAMN"), so the two can be joined.

HOW TO RUN IT (from the project folder)
    .venv/bin/python scripts/01_download_run_tables.py
    It takes under a minute and downloads about 2 MB, so the smoke test is simply
    running it.

OUTPUT
    data/raw/ena_runs.tsv                       the run table, one row per run
    data/raw/biosamples/biosamples_part_01.xml  the sample records, in batches of 150
    data/raw/DOWNLOAD_LOG.txt                   what was downloaded, from where, and when
"""

import csv
import time
import urllib.parse
from pathlib import Path

from download_tools import download_text, log_download

# ----------------------------------------------------------------------------------
# Settings
# ----------------------------------------------------------------------------------
BIOPROJECT = "PRJNA1135247"

# The columns we ask ENA for. "fastq_ftp", "fastq_bytes" and "fastq_md5" each hold
# two values separated by ";" (one for the forward-read file, one for the reverse).
ENA_FIELDS = [
    "run_accession",
    "sample_accession",
    "library_name",
    "read_count",
    "fastq_ftp",
    "fastq_bytes",
    "fastq_md5",
]
ENA_URL = "https://www.ebi.ac.uk/ena/portal/api/filereport"
NCBI_EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

# NCBI asks programs without an API key to send at most 3 requests per second,
# so we ask for 150 records at a time and wait between requests.
BATCH_SIZE = 150
SECONDS_BETWEEN_REQUESTS = 0.5

# ----------------------------------------------------------------------------------
# Files this script writes
# ----------------------------------------------------------------------------------
PROJECT_FOLDER = Path(__file__).resolve().parent.parent
RAW_FOLDER = PROJECT_FOLDER / "data" / "raw"
RUN_TABLE_FILE = RAW_FOLDER / "ena_runs.tsv"
BIOSAMPLE_FOLDER = RAW_FOLDER / "biosamples"
DOWNLOAD_LOG_FILE = RAW_FOLDER / "DOWNLOAD_LOG.txt"


def download_ena_run_table():
    """
    Download the ENA run table for the BioProject and save it to data/raw/ena_runs.tsv.

    Output: the path of the saved file.
    """
    query = {
        "accession": BIOPROJECT,
        "result": "read_run",
        "fields": ",".join(ENA_FIELDS),
        "format": "tsv",
    }
    url = ENA_URL + "?" + urllib.parse.urlencode(query)
    print("Downloading the run table from ENA...")
    text = download_text(url)
    RUN_TABLE_FILE.write_text(text)
    log_download(DOWNLOAD_LOG_FILE, "ENA run table for " + BIOPROJECT, url,
                 RUN_TABLE_FILE.relative_to(PROJECT_FOLDER))

    number_of_runs = len(text.strip().split("\n")) - 1  # minus the header line
    print("    saved " + str(number_of_runs) + " runs to " + str(RUN_TABLE_FILE.relative_to(PROJECT_FOLDER)))
    return RUN_TABLE_FILE


def read_sample_accessions(run_table_file):
    """
    Read the run table and list every different sample accession (SAMN...) in it.

    Input:  the run table file
    Output: a sorted list of sample accessions, each listed once
    Why: there are 3 runs per sample (COI, ITS2, 16S), but we only need each
    BioSample record once.
    """
    accessions = set()
    with open(run_table_file) as table:
        reader = csv.DictReader(table, delimiter="\t")
        for row in reader:
            accessions.add(row["sample_accession"])
    return sorted(accessions)


def download_biosample_records(accessions):
    """
    Download the BioSample records from NCBI in batches and save each batch as XML.

    Input:  the list of sample accessions
    Output: the number of batch files written
    """
    BIOSAMPLE_FOLDER.mkdir(parents=True, exist_ok=True)
    number_of_batches = 0
    for batch_start in range(0, len(accessions), BATCH_SIZE):
        batch = accessions[batch_start:batch_start + BATCH_SIZE]
        number_of_batches = number_of_batches + 1
        print("Downloading BioSample records, batch " + str(number_of_batches)
              + " (" + str(len(batch)) + " samples)...")

        form_fields = {"db": "biosample", "id": ",".join(batch), "retmode": "xml"}
        xml_text = download_text(NCBI_EFETCH_URL, form_fields=form_fields)

        batch_file = BIOSAMPLE_FOLDER / ("biosamples_part_" + str(number_of_batches).zfill(2) + ".xml")
        batch_file.write_text(xml_text)
        log_download(DOWNLOAD_LOG_FILE, "NCBI BioSample records, batch " + str(number_of_batches),
                     NCBI_EFETCH_URL, batch_file.relative_to(PROJECT_FOLDER))
        time.sleep(SECONDS_BETWEEN_REQUESTS)
    return number_of_batches


def main():
    RAW_FOLDER.mkdir(parents=True, exist_ok=True)

    run_table_file = download_ena_run_table()
    accessions = read_sample_accessions(run_table_file)
    print("The run table mentions " + str(len(accessions)) + " different samples.")

    number_of_batches = download_biosample_records(accessions)
    print("")
    print("Done. Saved the run table and " + str(number_of_batches) + " BioSample batch files in data/raw/.")


if __name__ == "__main__":
    main()
