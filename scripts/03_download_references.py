"""
03_download_references.py — Download the three reference libraries (one per marker).

WHAT THIS SCRIPT DOES
    A reference library is a big collection of DNA sequences whose species is already
    known. Our Smith-Waterman classifier compares each unknown ASV against every
    sequence in the library for that marker:
        COI  (arthropod diet) -> BOLD barcodes, cut to the region our COI primers copy
        16S  (gut bacteria)   -> SILVA 138, cut to the V4 region our 16S primers copy
        ITS2 (plant diet)     -> DB4Q2, a curated plant ITS2 database
    The download addresses, expected sizes and MD5 fingerprints are listed in
    config/sources.tsv, so you can see exactly which version of each library is used.

    Every file is checked after downloading (size + MD5). A file that is already
    complete is skipped, so it is safe to run this script again.

    The files are saved unchanged in data/raw/references/. The next script,
    04_prepare_references.py, turns them into our simple FASTA + taxonomy-table format.

HOW TO RUN IT (from the project folder)
    .venv/bin/python scripts/03_download_references.py
    About 1.1 GB in total; the ITS2 zip file alone is ~1 GB.
"""

import csv
from pathlib import Path

from download_tools import download_file, log_download

PROJECT_FOLDER = Path(__file__).resolve().parent.parent
SOURCES_FILE = PROJECT_FOLDER / "config" / "sources.tsv"
DOWNLOAD_LOG_FILE = PROJECT_FOLDER / "data" / "raw" / "DOWNLOAD_LOG.txt"


def read_sources(path):
    """Read config/sources.tsv: one row per file to download."""
    sources = []
    with open(path, encoding="utf-8", newline="") as table:
        reader = csv.DictReader(table, delimiter="\t")
        for row in reader:
            sources.append(row)
    return sources


def main():
    sources = read_sources(SOURCES_FILE)
    print("Downloading " + str(len(sources)) + " reference files (see config/sources.tsv)...")
    for source in sources:
        destination = PROJECT_FOLDER / source["saved_as"]
        expected_bytes = int(source["expected_bytes"])
        megabytes = round(expected_bytes / 1_000_000, 1)
        print("- " + source["name"] + " (" + source["marker"] + ", " + str(megabytes) + " MB)")

        outcome = download_file(source["url"], destination,
                                expected_bytes=expected_bytes, expected_md5=source["expected_md5"])
        if outcome == "downloaded":
            print("    downloaded and checked (size + MD5 match)")
            log_download(DOWNLOAD_LOG_FILE, "reference file " + source["name"], source["url"], source["saved_as"])
        else:
            print("    already complete, skipped")
    print("")
    print("All reference files are present and checked.")


if __name__ == "__main__":
    main()
