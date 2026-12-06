# Step 05. Download paired sequencing reads
# Uses birds.tsv and runs.tsv. The --subset flag selects checkpoint birds.
# Writes paired FASTQ files under data/raw/fastq/<MARKER>/.
# Reads come from ENA, checked with ENA's MD5 fingerprints. ENA cannot serve a few files
# (their address now leads to a folder), so those runs are fetched from NCBI with the
# SRA Toolkit instead: the same reads and quality scores, only the read names differ.

import argparse
import gzip
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from tools import download_file, read_tsv

PROJECT = Path(__file__).resolve().parent.parent

# The checkpoint selects up to five birds per species on Hawaiʻi and Maui.
SUBSET_SPECIES = ["APAP", "IIWI", "HAAM", "WAWE"]
SUBSET_ISLANDS = ["Hawaii", "Maui"]
SUBSET_BIRDS_PER_GROUP = 5

FASTERQ_DUMP = "/opt/apps/software/bio/SRA-Toolkit/3.0.3-gompi-2022a/bin/fasterq-dump"  # on Koa


def choose_birds(birds, use_subset):
    """Return the study birds, or only the checkpoint subset."""
    chosen = []
    count_per_group = {}
    for bird in birds:
        if bird["include_in_study"] != "yes":
            continue
        if use_subset:
            if bird["species_code"] not in SUBSET_SPECIES or bird["island"] not in SUBSET_ISLANDS:
                continue
            group = bird["species_code"] + " " + bird["island"]
            count_per_group[group] = count_per_group.get(group, 0) + 1
            if count_per_group[group] > SUBSET_BIRDS_PER_GROUP:
                continue
        chosen.append(bird["sample_name"])
    return chosen


def download_one(job):
    url, destination, md5, run_accession = job
    try:
        return destination.name + ": " + download_file(url, destination, md5)
    except RuntimeError:
        return destination.name + ": FAILED"


def fetch_from_ncbi(run_accession, sample_name, folder):
    """Get both read files of one run from NCBI and save them under the usual names."""
    temporary = folder / ("ncbi_" + run_accession)
    subprocess.run([FASTERQ_DUMP, "--split-files", "--outdir", str(temporary), "--temp", str(temporary),
                    run_accession], check=True, capture_output=True)
    for read in ["1", "2"]:
        with open(temporary / (run_accession + "_" + read + ".fastq"), "rb") as source:
            with gzip.open(folder / (sample_name + "_R" + read + ".fastq.gz"), "wb") as target:
                shutil.copyfileobj(source, target)
    shutil.rmtree(temporary)


# Workflow
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--marker", required=True, choices=["COI", "ITS2", "16S"])
    parser.add_argument("--subset", action="store_true")
    args = parser.parse_args()

    # 1. Select the study cohort.
    birds = read_tsv(PROJECT / "data" / "processed" / "birds.tsv")
    chosen = choose_birds(birds, args.subset)
    folder = PROJECT / "data" / "raw" / "fastq" / args.marker

    # 2. Match the selected runs to both FASTQ files.
    jobs = []
    sample_of_run = {}
    for run in read_tsv(PROJECT / "data" / "processed" / "runs.tsv"):
        if run["marker"] == args.marker and run["sample_name"] in chosen:
            sample_of_run[run["run_accession"]] = run["sample_name"]
            for read in ["1", "2"]:
                destination = folder / (run["sample_name"] + "_R" + read + ".fastq.gz")
                jobs.append((run["fastq_" + read + "_url"], destination, run["fastq_" + read + "_md5"],
                             run["run_accession"]))
    print(args.marker + ": " + str(len(jobs)) + " files")

    # 3. Download or verify the files from ENA.
    with ThreadPoolExecutor(max_workers=8) as pool:
        messages = list(pool.map(download_one, jobs))
    ena_failed = []
    for k in range(len(jobs)):
        print(messages[k])
        run_accession = jobs[k][3]
        if "FAILED" in messages[k] and run_accession not in ena_failed:
            ena_failed.append(run_accession)

    # 4. Fetch the runs ENA could not serve from NCBI. Stop with an error if any are
    # still missing, so the next step does not quietly run without those birds.
    still_missing = 0
    for run_accession in ena_failed:
        try:
            fetch_from_ncbi(run_accession, sample_of_run[run_accession], folder)
            print(run_accession, sample_of_run[run_accession] + ": fetched from NCBI instead of ENA")
        except (OSError, subprocess.CalledProcessError) as error:
            print(run_accession + ": FAILED at NCBI too:", error)
            still_missing = still_missing + 1
    if still_missing > 0:
        sys.exit(str(still_missing) + " runs could not be downloaded. Run this step again; finished files are kept.")


if __name__ == "__main__":
    main()
